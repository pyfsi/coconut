/* 3D Fluent: one-way or two-way actuator-line coupling. */
#include "alm_common.h"

real local_theta[NYARNPOINTS];
real sample_coordinates[NYARNPOINTS][N_CIRC_S+1][3];
real sampled_velocity[NYARNPOINTS][N_CIRC_S+1][3];

void calculate_air_velocity_density_yarn_orientation()
{
#if RP_NODE
    if (!TWO_WAY_COUPLING) { sample_one_way_flow(); return; }
    int point, n, d;
    real norm_vel, r, g, omega, mag;
    real v[3], e_v[3], e_drag[3], centroid[3], dist[3], grad[3];
    cell_t cell;
    Thread *cell_thread;
    Domain *domain;
    domain = Get_Domain(1);

    real work[NYARNPOINTS*(N_CIRC_S+1)*3];
    for (n = 0; n < NYARNPOINTS*(N_CIRC_S+1)*3; n++)
    {
        work[n] = 0.0;
    }
    real iwork[N_CIRC_S+1];
    for (n = 0; n < N_CIRC_S+1; n ++)
    {
        iwork[n] = 0.0;
    }
    real iiwork[NYARNPOINTS*NSCALARS];
    for (n = 0; n < NYARNPOINTS*NSCALARS; n++)
    {
        iiwork[n] = 0.0;
    }

    /* Initialize values */
    for (point = 0; point < NYARNPOINTS; point++)
    {
        for (n = 0; n < NSCALARS; n++)
        {
            air_values[point][n] = 0.0;
        }
        for (n = 0; n < N_CIRC_S+1; n ++)
        {
            yarn_points[point].vs_w[n] = 0.0;
            NV_S(sample_coordinates[point][n], =, 0.0);
            NV_S(sampled_velocity[point][n], =, 0.0);
        }
    }

    /* Initial actuator-point velocity from shared inverse-distance interpolation. */
    for(point=0;point<NYARNPOINTS;point++)
    {
        if(yarn_points[point].found && myid==yarn_points[point].partition && yarn_points[point].active)
        {
            inverse_distance_interpolation(point,sampled_velocity[point][0],grad);
        }
    }
    /* Synchronize velocities over different processors, as this is needed to compute the new sampling point */
    PRF_GRSUM(&sampled_velocity[0][0][0], NYARNPOINTS*(N_CIRC_S+1)*3, work);

    /* Get sampling point from velocity at actuator point */
    for (point = 0; point < NYARNPOINTS; point++)
    {
        if (yarn_points[point].found && yarn_points[point].active)
        {
            NV_VV(e_v, =, sampled_velocity[point][0], -, yarn_velocities[point]);  // Compute relative velocity
            NV_S(sampled_velocity[point][0], =, 0.0);   // Clear stored velocity
            mag = NV_MAG(e_v);
            if (mag > DBL_EPSILON)
            {
                NV_S(e_v, /=, mag);
            }
            else
            {
                NV_S(e_v, *=, 0.0);
            }
            r = YARN_DIAMETER;  // Sample at radius equal to yarn diameter
            local_theta[point] = acos(fmax(-1.0, fmin(1.0, NV_DOT(e_v, yarn_tangent[point]))));

            /* Cross-flow component */
            NV_V_VS(e_drag, =, e_v, -, yarn_tangent[point], *, NV_DOT(e_v, yarn_tangent[point]));
            mag = NV_MAG(e_drag);
            if (mag > DBL_EPSILON)
            {
                NV_S(e_drag, /=, mag);
            }
            else
            {
                NV_S(e_drag, *=, 0.0);
            }
            NV_V_VS(sample_coordinates[point][0], =, yarn_coordinates[point], -, e_drag, *, r);

            /* Axial flow component */
            real base_vec[3], u[3], e_z[3];
            real alpha_inc, beta;

            NV_S(e_z, =, 0.0);
            e_z[2] = 1.0;
            alpha_inc = 2*M_PI/N_CIRC_S;

            /* Construct rotation vector */
            NV_CROSS(u, e_z, yarn_tangent[point]);
            mag = NV_MAG(u);
            beta = atan2(mag, yarn_tangent[point][2]);
            if (mag > DBL_EPSILON)
            {
                NV_S(u, /=, mag);
            }
            else
            {
                NV_S(u, *=, 0.0);
            }

            for (n = 0; n < N_CIRC_S; n++)
            {
                /* Construct circle points in xy-plane around origin */
                base_vec[0] = r*cos(alpha_inc*n);
                base_vec[1] = r*sin(alpha_inc*n);
                base_vec[2] = 0.0;

                /* Construct rotated circle points */
                if (mag > DBL_EPSILON)
                {
                    sample_coordinates[point][n+1][0] = yarn_coordinates[point][0] + (cos(beta)+u[0]*u[0]*(1-cos(beta)))*base_vec[0] + (u[0]*u[1]*(1-cos(beta))-u[2]*sin(beta))*base_vec[1];
                    sample_coordinates[point][n+1][1] = yarn_coordinates[point][1] + (u[1]*u[0]*(1-cos(beta))+u[2]*sin(beta))*base_vec[0] + (cos(beta)+u[1]*u[1]*(1-cos(beta)))*base_vec[1];
                    sample_coordinates[point][n+1][2] = yarn_coordinates[point][2] + (u[2]*u[0]*(1-cos(beta))-u[1]*sin(beta))*base_vec[0] + (u[2]*u[1]*(1-cos(beta))+u[0]*sin(beta))*base_vec[1];
                }
                else  // yarn_tangent is already aligned with e_z: no rotation possible/needed
                {
                    NV_VV(sample_coordinates[point][n+1], =, yarn_coordinates[point], +, base_vec);
                }
            }
        }
    }

    /* Integral velocity sampling at new sample points */
    thread_loop_c(cell_thread, domain)
	{
		begin_c_loop_int(cell, cell_thread) // Only loop over interior cells to avoid double counting!
		{
		    C_CENTROID(centroid, cell, cell_thread);
		    for(point = 0; point < NYARNPOINTS; point++)
		    {
		        if (yarn_points[point].found && yarn_points[point].active)
		        {
		            /* Cross-flow sampling */
		            NV_VV(dist, =, sample_coordinates[point][0], -, centroid);
                    g = pow(G_EPS, -3.0) * pow(M_PI, -1.5) * exp(-NV_MAG2(dist)/pow(G_EPS, 2.0)) * C_VOLUME(cell, cell_thread);
                   	yarn_points[point].vs_w[0] += g;

		            sampled_velocity[point][0][0] += g * C_U(cell, cell_thread);
		            sampled_velocity[point][0][1] += g * C_V(cell, cell_thread);
		            sampled_velocity[point][0][2] += g * C_W(cell, cell_thread);

                    /* Axial flow sampling */
                    for (n = 0; n < N_CIRC_S; n ++)
                    {
                        NV_VV(dist, =, sample_coordinates[point][1+n], -, centroid);
                        g = pow(G_EPS, -3.0) * pow(M_PI, -1.5) * exp(-NV_MAG2(dist)/pow(G_EPS, 2.0))* C_VOLUME(cell, cell_thread);
                        yarn_points[point].vs_w[1+n] += g;
                        sampled_velocity[point][1+n][0] += g * C_U(cell, cell_thread);
                        sampled_velocity[point][1+n][1] += g * C_V(cell, cell_thread);
                        sampled_velocity[point][1+n][2] += g * C_W(cell, cell_thread);
                    }
		        }
		    }
		} end_c_loop_int(cell, cell_thread)
    }

    /* Synchronize velocities over different processors, as this is needed to compute the correct flow angle */
    PRF_GRSUM(&sampled_velocity[0][0][0], NYARNPOINTS*(N_CIRC_S+1)*3, work);

    /* Synchronize sum of weights across processors */
    for (point = 0; point < NYARNPOINTS; point ++)
    {
        if (yarn_points[point].found && yarn_points[point].active)
        {
            PRF_GRSUM(&yarn_points[point].vs_w[0], N_CIRC_S+1, iwork);
        }
    }

    /* Now get the other flow variables (density, viscosity, pressure gradient) and flow orientation */
    for (point = 0; point < NYARNPOINTS; point++)
    {
        if (myid == yarn_points[point].partition && yarn_points[point].active)
        {
            if (yarn_points[point].found)
            {
                /* Use blending function to distinguish between cross-flow sampling and axial flow sampling and make velocity relative to yarn velocity*/
                omega = pow(cos(local_theta[point]), 10);
                for (d = 0; d < 3; d ++)
                {
                    air_values[point][SCALAR_U+d] = (1 - omega) * sampled_velocity[point][0][d] / yarn_points[point].vs_w[0] - yarn_velocities[point][d];
                    for (n = 0; n < N_CIRC_S; n++)
                    {
                        air_values[point][SCALAR_U+d] += omega * sampled_velocity[point][1+n][d] / (N_CIRC_S * yarn_points[point].vs_w[1+n]);
                    }
                }
            }
            else set_ambient_conditions(point);
            set_flow_angle(point);
        }
    }
    /* Synchronize flow variables */
    PRF_GRSUM(&air_values[0][0], NYARNPOINTS*NSCALARS, iiwork);
#endif /* RP_NODE */
}

DEFINE_ON_DEMAND(set_source)
{
#if RP_NODE
    /* Calculate new yarn forces */
    calculate_air_velocity_density_yarn_orientation();
    calculate_yarn_forces();

    if (!TWO_WAY_COUPLING) return;

    /* Calculate momentum sources and store in UDM's */

    Domain *domain;
    domain = Get_Domain(1);
    Thread *cell_thread;
    cell_t cell;
    int point;
    real centroid[3], r[3], r_n[3], t[3], yt[3], yt_n[3], dist[3], force[3];
    real g, l_elem, p_s, p_n;

    thread_loop_c(cell_thread, domain)
    {
        begin_c_loop_int(cell, cell_thread)
        {
            /* Initialize all UDMI's at zero value */
            C_UDMI(cell, cell_thread, UDMI_FMAG) = 0.0;
            C_UDMI(cell, cell_thread, UDMI_SX) = 0.0;
            C_UDMI(cell, cell_thread, UDMI_SY) = 0.0;
            C_UDMI(cell, cell_thread, UDMI_SZ) = 0.0;

            C_CENTROID(centroid, cell, cell_thread);

            /* For each yarn point (actuator element), calculate distance to current cell and apply Gaussian smoothing */
            for (point = 0; point < NYARNPOINTS-1; point++)
            {
                /* Calculate tangential coordinate of current actuator element and element length */
                NV_VV(t, =, yarn_coordinates[point+1], -, yarn_coordinates[point]);
                NV_VV(r, =, centroid, -, yarn_coordinates[point]);
                NV_VV(r_n, =, centroid, -, yarn_coordinates[point+1]);
                l_elem = NV_MAG(t);
                if (l_elem <= DBL_EPSILON) continue;
                p_s = NV_DOT(r, t) / pow(l_elem, 2);

                /* Get local tangents to yarn points and align with actuator element orientation */
                NV_V(yt, =, yarn_tangent[point]);
                if (NV_DOT(yt, t) < 0.0)
                {
                    NV_S(yt, *=, -1.0);
                }
                NV_V(yt_n, =, yarn_tangent[point+1]);
                if (NV_DOT(yt_n, t) < 0.0)
                {
                    NV_S(yt_n, *=, -1.0);
                }

                /* Cell is influenced by current actuator element */
                if ((NV_DOT(yt, r) >= 0.0) && (NV_DOT(yt_n, r_n) < 0.0))
                {
                    if ((p_s >= 0.0) && (p_s <= 1.0))  // Concave case automatically covered due to outer if-loop
                    {
                        /* Calculate radial distance to current actuator element */
                        NV_CROSS(dist, r, t);
                        p_n = NV_MAG(dist) / l_elem;
                    }
                    /* Treat convex angles */
                    else if (p_s < 0.0)
                    {
                        p_s = 0.0;
                        p_n = NV_MAG(r);
                    }
                    else // if (p_s > 1.0)
                    {
                        p_s = 1.0;
                        p_n = NV_MAG(r_n);
                    }

                    /* Interpolate forces, calculate 2D Gaussian spreading factor, apply to cell UDMI's */
                    NV_VS_VS(force, =, yarn_forces[point], *, (1-p_s), +, yarn_forces[point+1], *, p_s);
                    g = 1.0 / (G_EPS * G_EPS * M_PI) * exp(-(p_n*p_n)/(G_EPS*G_EPS));

                    C_UDMI(cell, cell_thread, UDMI_FMAG) += g * NV_MAG(force);
                    C_UDMI(cell, cell_thread, UDMI_SX) -= g * force[0];
                    C_UDMI(cell, cell_thread, UDMI_SY) -= g * force[1];
                    C_UDMI(cell, cell_thread, UDMI_SZ) -= g * force[2];
                }
            }
        } end_c_loop_int(cell, cell_thread)
    }
#endif /* RP_NODE */
}

DEFINE_SOURCE(xmom_source, cell, cell_thread, dS, eqn)
{
	real source;
	source = TWO_WAY_COUPLING ? C_UDMI(cell, cell_thread, UDMI_SX) : 0.0;
	dS[eqn] = 0.0;

	return source;
}

DEFINE_SOURCE(ymom_source, cell, cell_thread, dS, eqn)
{
	real source;
	source = TWO_WAY_COUPLING ? C_UDMI(cell, cell_thread, UDMI_SY) : 0.0;
	dS[eqn] = 0.0;

	return source;
}

DEFINE_SOURCE(zmom_source, cell, cell_thread, dS, eqn)
{
	real source;
	source = TWO_WAY_COUPLING ? C_UDMI(cell, cell_thread, UDMI_SZ) : 0.0;
	dS[eqn] = 0.0;

	return source;
}

DEFINE_ON_DEMAND(store_traction)
{
    store_traction_func();
}

DEFINE_ON_DEMAND(store_velocities)
{
    store_velocities_func();
}

DEFINE_ON_DEMAND(read_coordinates)
{
    read_coordinates_func();
}

DEFINE_ON_DEMAND(increase_time)
{
    increase_time_func();
}

DEFINE_ON_DEMAND(store_coordinates_id)
{
    store_coordinates_id_func();
}
