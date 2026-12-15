#include "udf.h"
#include "cxndsearch.h"
#include <math.h>
#include <stdio.h>

/* Interpolate density, yarn orientation, dynamic viscosity and velocity components */
#define SCALAR_R 0
#define SCALAR_THETA 1
#define SCALAR_MU 2
#define SCALAR_PX 3
#define SCALAR_PY 4
#define SCALAR_PZ 5
#define SCALAR_U 6
#define SCALAR_V 7
#define SCALAR_W 8
#define NSCALARS 9

/* Parameters */
#define NYARNPOINTS |NYARNPOINTS|
#define YARN_DIAMETER |YARN_DIAMETER|
#define DELTA_T |DELTA_T|
#define UNSTEADY 1
#define P_ATM |P_ATM|
#define T_ATM |T_ATM|
#define R 287.05

typedef struct neighbour_cell_struct {
    cxboolean active;
    cell_t cell;
    Thread *cell_thread;
    real inv_dist;  // inverse distance between cell center and actuator point
} Neighbour_Cell;

typedef struct yarn_point_struct {
	int partition;
	Neighbour_Cell neighbours[4];  // Assumption: by default quadrilateral cells (polyhedral cells prohibited)
	cell_t cell;
	Thread *cell_thread;
	cxboolean found;
	real inv_dist;  // inverse distance between cell center and actuator point
	real inv_dist_sum;  // sum of inverse distance interpolation weights
} Yarn_Point;

/* Global variables */
/* These global variables are not allocated in a dynamic manner, as it is hard to do so. 
Moreover, they are needed during the entire timestep, so there is not much gain in allocating them dynamically.
At the moment, only 1 yarn is defined, but by adding an extra dimension to these arrays, this can be changed rather easily. */
Yarn_Point yarn_points[NYARNPOINTS];
real yarn_coordinates[NYARNPOINTS][3];
real yarn_coordinates_old[NYARNPOINTS][3];
real yarn_tangent[NYARNPOINTS][3];
real yarn_velocities[NYARNPOINTS][3];
real yarn_forces[NYARNPOINTS][3];
real air_values[NYARNPOINTS][NSCALARS];

int timestep = 0;


  /*------------------*/
 /* helper_functions */
/*------------------*/


real get_magnitude(real vector[3])
{
    real magnitude;
    int index;

    magnitude = 0.0;

    for (index=0; index<3; index++)
    {
        magnitude += vector[index]*vector[index];
    }

    return sqrt(magnitude);
}

real get_inner_product(real vector_A[3], real vector_B[3])
{
    real magnitude;
    int index;

    magnitude = 0.0;

    for (index=0; index<3; index++)
    {
        magnitude += vector_A[index]*vector_B[index];
    }

    return magnitude;
}

void read_yarn_points(char file_name[256])
{
#if RP_HOST
    FILE *input;
    int n_points, point, d;
    real mag;

    if (NULLP(input = fopen(file_name, "r"))) {
        Error("\nUDF-error: Unable to open %s for reading\n", file_name);
        exit(1);
    }

    fscanf(input, "%i", &n_points);
    if (NYARNPOINTS != n_points)
    {
        Error("UDF-error: Number of nodes (%i) not as expected (%i)\n", n_points, NYARNPOINTS);
        exit(1);
    }

    for (point = 0; point < NYARNPOINTS; point++)
    {
        for (d=0; d<6; d++)
        {
            if (d<3) {
                fscanf(input, "%lf", &yarn_coordinates[point][d]);
            }
            else {
                fscanf(input, "%lf", &yarn_tangent[point][d-3]);
            }
        }
        mag = get_magnitude(yarn_tangent[point]);
        for (d=0; d<3; d++)
        {
            yarn_tangent[point][d] /= mag;
        }
    }
    fclose(input);

#endif /* RP_HOST */

    host_to_node_real(&yarn_coordinates[0][0], 3*NYARNPOINTS);
    host_to_node_real(&yarn_tangent[0][0], 3*NYARNPOINTS);
}

void find_cell_at_yarn_points(Yarn_Point point_struct[NYARNPOINTS], real coordinate_list[NYARNPOINTS][3])
{
#if RP_NODE
    CX_Cell_Id *cx_cell;
    static ND_Search *domain_table = NULL;
    int point, nwithforce, n;
    real centroid[ND_ND], dist[ND_ND], proj_point[ND_ND], sum;
    cell_t cell, cell_other;
    face_t face;
	Thread *cell_thread, *cell_thread_other, *face_thread;

    /* initialize all yarn points as not found and its neighbours as not active */
	for (point = 0; point < NYARNPOINTS; point++)
	{
		point_struct[point].found = FALSE;
		point_struct[point].partition = -1;  // Reset partition to a negative value, gets overwritten later on
		for (n = 0; n < 4; n++)
		{
		    point_struct[point].neighbours[n].active = FALSE;
		}
	}

    /* search for points */
    domain_table = CX_Start_ND_Point_Search(domain_table, TRUE, -1);
    for (point = 0; point < NYARNPOINTS; point++)
    {
        /* project yarn point on 2D axisymmetric plane */
        proj_point[0] = coordinate_list[point][0];
        proj_point[1] = sqrt(pow(coordinate_list[point][1], 2.0)+pow(coordinate_list[point][2], 2.0));
        cx_cell = CX_Find_Cell_With_Point(domain_table, proj_point, 0.0);
        if (cx_cell)
        {
            point_struct[point].found = TRUE;
            cell = RP_CELL(cx_cell);
            cell_thread = RP_THREAD(cx_cell);
            if (C_NFACES(cell, cell_thread) > 4)
                {
                    Error("UDF-Error: cell %i has %i faces (maximum allowed: 4). \n", cell, C_NFACES(cell, cell_thread));
                }
            if (myid == C_PART(cell, cell_thread))  // Check if myid is process that has 'cell' as internal cell
            {
                point_struct[point].partition = myid;
                sum = 0.0;
                point_struct[point].cell = cell;
                point_struct[point].cell_thread = cell_thread;
                C_CENTROID(centroid, cell, cell_thread);
                NV_VV(dist, =, proj_point, -, centroid);
                if (NV_MAG(dist) > DBL_EPSILON)  // Check if actuator point does not coincide with cell center
                {
                    point_struct[point].inv_dist = 1.0 / NV_MAG(dist);
                    sum += 1.0 / NV_MAG(dist);
                    c_face_loop(cell, cell_thread, n)  // Construct inverse distance interpolation stencil from neighbours
                    {
                        face = C_FACE(cell, cell_thread, n);
                        face_thread = C_FACE_THREAD(cell, cell_thread, n);
                        if (!BOUNDARY_FACE_THREAD_P(face_thread))  // Check if face is not at domain boundary
                        {
                            point_struct[point].neighbours[n].active = TRUE;
                            if ((F_C0(face, face_thread) == cell) && (THREAD_T0(face_thread) == cell_thread))
                            {
                                cell_other = F_C1(face, face_thread);
                                cell_thread_other = THREAD_T1(face_thread);
                            }
                            else
                            {
                                cell_other = F_C0(face, face_thread);
                                cell_thread_other = THREAD_T0(face_thread);
                            }
                            point_struct[point].neighbours[n].cell = cell_other;
                            point_struct[point].neighbours[n].cell_thread = cell_thread_other;
                            C_CENTROID(centroid, cell_other, cell_thread_other);
                            NV_VV(dist, =, proj_point, -, centroid);
                            point_struct[point].neighbours[n].inv_dist = 1.0 / NV_MAG(dist);
                            sum += 1.0 / NV_MAG(dist);
                        }
                    }
                }
                else
                {
                    point_struct[point].inv_dist = 1.0;
                    sum += 1.0;
                }
                point_struct[point].inv_dist_sum = sum;
            }
        }
    }
    domain_table = CX_End_ND_Point_Search(domain_table);

    nwithforce = 0;
    for (point = 0; point < NYARNPOINTS; point ++)
    {
        point_struct[point].partition = PRF_GIHIGH1(point_struct[point].partition);
        point_struct[point].found = PRF_GBOR1(point_struct[point].found);
        if (point_struct[point].found && (myid == point_struct[point].partition))
        {
            nwithforce++;
        }
        else if (!point_struct[point].found)
        {
            /* Assign a processor to this yarn point, so that all the points get a processor. Divise equally. */
            point_struct[point].partition = point % compute_node_count;
        }
    }

    nwithforce = PRF_GISUM1(nwithforce);
    /*if (myid == 0) {printf("\n%i of %i points found in fluid domain\n", nwithforce, NYARNPOINTS); fflush(stdout);}*/

#endif /* RP_NODE */
}

void set_yarn_velocities()
{
#if RP_NODE
    int point, d;
    if ((UNSTEADY) && (timestep > 0))
    {
        for (point = 0; point < NYARNPOINTS; point++)
        {
            for (d=0; d<3; d++)
            {
                yarn_velocities[point][d] = (yarn_coordinates[point][d]-yarn_coordinates_old[point][d])/DELTA_T;
            }
        }
    }
    else
    {
        for (point = 0; point < NYARNPOINTS; point++)
        {
             for (d=0; d<3; d++)
            {
                yarn_velocities[point][d] = 0.0;
                yarn_coordinates_old[point][d] = yarn_coordinates[point][d];
            }
        }
    }
#endif /* RP_NODE */
}

void calculate_air_velocity_density_yarn_orientation()
{
#if RP_NODE
    int point, n, d;
    real dot_prod, norm_tan, norm_vel;
    cell_t cell;
    Thread *cell_thread;

    real work[NYARNPOINTS*NSCALARS];
    for (n = 0; n < NYARNPOINTS*NSCALARS; n++)
    {
        work[n] = 0.0;
    }

    /* Initialize values */
    for (point = 0; point < NYARNPOINTS; point++)
    {
        for (n = 0; n < NSCALARS; n++)
        {
            air_values[point][n] = 0.0;
        }
    }

    /* Inverse distance sampling at actuator point */
    for(point = 0; point < NYARNPOINTS; point++)
    {
        if (yarn_points[point].found && (myid == yarn_points[point].partition))
        {
            cell = yarn_points[point].cell;
            cell_thread = yarn_points[point].cell_thread;
            /* Inverse distance interpolation: owner cell */
            air_values[point][SCALAR_U] = yarn_points[point].inv_dist / yarn_points[point].inv_dist_sum * C_U(cell, cell_thread);
            air_values[point][SCALAR_V] = yarn_points[point].inv_dist / yarn_points[point].inv_dist_sum * C_V(cell, cell_thread);
            air_values[point][SCALAR_R] = yarn_points[point].inv_dist / yarn_points[point].inv_dist_sum * C_R(cell, cell_thread);
            air_values[point][SCALAR_MU] = yarn_points[point].inv_dist / yarn_points[point].inv_dist_sum * C_MU_L(cell, cell_thread);
            air_values[point][SCALAR_PX] = yarn_points[point].inv_dist / yarn_points[point].inv_dist_sum * C_P_RG(cell, cell_thread)[0];
            air_values[point][SCALAR_PY] = yarn_points[point].inv_dist / yarn_points[point].inv_dist_sum * C_P_RG(cell, cell_thread)[1];
            /* Secondly: contribution of neighbour cells */
            for (n = 0; n < 4; n++)
            {
                if (yarn_points[point].neighbours[n].active)
                {
                    air_values[point][SCALAR_U] += yarn_points[point].neighbours[n].inv_dist / yarn_points[point].inv_dist_sum * C_U(yarn_points[point].neighbours[n].cell, yarn_points[point].neighbours[n].cell_thread);
                    air_values[point][SCALAR_V] += yarn_points[point].neighbours[n].inv_dist / yarn_points[point].inv_dist_sum * C_V(yarn_points[point].neighbours[n].cell, yarn_points[point].neighbours[n].cell_thread);
                    air_values[point][SCALAR_R] += yarn_points[point].neighbours[n].inv_dist / yarn_points[point].inv_dist_sum * C_R(yarn_points[point].neighbours[n].cell, yarn_points[point].neighbours[n].cell_thread);
                    air_values[point][SCALAR_MU] += yarn_points[point].neighbours[n].inv_dist / yarn_points[point].inv_dist_sum * C_MU_L(yarn_points[point].neighbours[n].cell, yarn_points[point].neighbours[n].cell_thread);
                    air_values[point][SCALAR_PX] += yarn_points[point].neighbours[n].inv_dist / yarn_points[point].inv_dist_sum * C_P_RG(yarn_points[point].neighbours[n].cell, yarn_points[point].neighbours[n].cell_thread)[0];
                    air_values[point][SCALAR_PY] += yarn_points[point].neighbours[n].inv_dist / yarn_points[point].inv_dist_sum * C_P_RG(yarn_points[point].neighbours[n].cell, yarn_points[point].neighbours[n].cell_thread)[1];
                }
            }
            /* Project velocity and pressure gradient back to 3D */
            air_values[point][SCALAR_W] = air_values[point][SCALAR_V] * yarn_coordinates[point][2]/sqrt(pow(yarn_coordinates[point][1], 2.0) + pow(yarn_coordinates[point][2], 2.0));
            air_values[point][SCALAR_V] *= yarn_coordinates[point][1]/sqrt(pow(yarn_coordinates[point][1], 2.0) + pow(yarn_coordinates[point][2], 2.0));
            air_values[point][SCALAR_PZ] = air_values[point][SCALAR_PY] * yarn_coordinates[point][2]/sqrt(pow(yarn_coordinates[point][1], 2.0) + pow(yarn_coordinates[point][2], 2.0));
            air_values[point][SCALAR_PY] *= yarn_coordinates[point][1]/sqrt(pow(yarn_coordinates[point][1], 2.0) + pow(yarn_coordinates[point][2], 2.0));

            /* Make velocity relative to yarn velocity */
            for (d = 0; d < 3; d ++)
            {
                air_values[point][SCALAR_U+d] -= yarn_velocities[point][d];
            }

            /* Compute the orientation of the thread with respect to the flow */
            dot_prod = 0.0;
            norm_tan = 0.0;
            norm_vel = 0.0;
            for (d = 0; d < 3; d++)
            {
                dot_prod += yarn_tangent[point][d] * air_values[point][SCALAR_U+d];
                norm_tan += pow(yarn_tangent[point][d], 2);
                norm_vel += pow(air_values[point][SCALAR_U+d], 2);
            }
            if ((sqrt(norm_tan) < DBL_EPSILON) || (sqrt(norm_vel) < DBL_EPSILON))
            {
                dot_prod = 0.0;
            }
            else
            {
                dot_prod = dot_prod / (sqrt(norm_tan) * sqrt(norm_vel));
            }
            air_values[point][SCALAR_THETA] = acos(dot_prod);
        }
        else if ((!yarn_points[point].found) && (myid == yarn_points[point].partition))
        {
            /* If yarn is out of domain: set atmospheric values and zero flow velocity, but compute on one core only */
            air_values[point][SCALAR_R] = P_ATM / (R * T_ATM);
            air_values[point][SCALAR_MU] = 0.000001458 * pow(T_ATM, 1.5)/ (T_ATM + 110.56);  // Sutherland's law for air
            air_values[point][SCALAR_PX] = 0.0;
            air_values[point][SCALAR_PY] = 0.0;
            air_values[point][SCALAR_PZ] = 0.0;
            for (d = 0; d < 3; d ++)
            {
                air_values[point][SCALAR_U+d] = - yarn_velocities[point][d];
            }

            /* Compute the orientation of the thread with respect to the flow */
            dot_prod = 0.0;
            norm_tan = 0.0;
            norm_vel = 0.0;
            for (d = 0; d < 3; d++)
            {
                dot_prod += yarn_tangent[point][d] * air_values[point][SCALAR_U+d];
                norm_tan += pow(yarn_tangent[point][d], 2);
                norm_vel += pow(air_values[point][SCALAR_U+d], 2);
            }
            if ((sqrt(norm_tan) < DBL_EPSILON) || (sqrt(norm_vel) < DBL_EPSILON))
            {
                dot_prod = 0.0;
            }
            else
            {
                dot_prod = dot_prod / (sqrt(norm_tan) * sqrt(norm_vel));
            }
            air_values[point][SCALAR_THETA] = acos(dot_prod);
        }
    }
    /* Synchronize flow variables */
    PRF_GRSUM(&air_values[0][0], NYARNPOINTS*NSCALARS, work);

#endif /* RP_NODE */
}

real get_axial_coefficient(real _Re, real _theta)
{
    real _c;
    _c = 0.900 * pow(_Re, -0.316) * pow(fabs(cos(_theta)), 1.355) + 0.078 * pow(fabs(sin(2*_theta)), 1.120);
    return _c;
}

real get_transversal_coefficient(real _Re, real _theta)
{
    real _c;
    _c = 0.811 * pow(fabs(sin(_theta)), 1.395) + 10.593 * pow(_Re, -0.847) * pow(fabs(sin(_theta)), 0.895);
    return _c;
}

void calculate_yarn_forces()
{
#if RP_NODE
    int point, d;
    real e_drag[3], e_v[3], velocity[3], f_a[3], f_drag[3], f_pres[3], grad_p[3];
    real Re, p_dyn, c_a, c_td, multiplier, mag, dp;

    for (point = 0; point < NYARNPOINTS; point++)
    {
        /* Initialize with zero force */
        /* Calculate local reference frame */
        for (d = 0; d < 3; d++)
        {
            yarn_forces[point][d] = 0.0;
            velocity[d] = air_values[point][SCALAR_U+d];
        }
        /* Avoid NaN values at zero velocity */
        mag = get_magnitude(velocity);
        if (mag > DBL_EPSILON)
        {
            for (d = 0; d < 3; d++)
            {
                e_v[d] = velocity[d]/mag;
            }
            dp = get_inner_product(e_v, yarn_tangent[point]);
            for (d = 0; d < 3; d++)
            {
                e_drag[d] = e_v[d] - yarn_tangent[point][d]*dp;
            }
            mag = get_magnitude(e_drag);
            if (mag < DBL_EPSILON)
            {
                for (d = 0; d < 3; d++)
                {
                    e_drag[d] = 0.0;
                }
            }
            else
            {
                for (d = 0; d < 3; d++)
                {
                    e_drag[d] /= mag;
                }
            }

            /* Check orientation of flow w.r.t. yarn tangent vector */
            if (get_inner_product(e_v, yarn_tangent[point]) >= 0.)
            {
                multiplier = 1.;
            }
            else
            {
                multiplier = -1.;
            }

            /* Calculate flow values */
            Re = air_values[point][SCALAR_R] * get_magnitude(velocity) * YARN_DIAMETER / air_values[point][SCALAR_MU];
            p_dyn = 0.5 * air_values[point][SCALAR_R] * pow(get_magnitude(velocity), 2.0) * YARN_DIAMETER;

            /* Calculate axial force on yarn */
            c_a = get_axial_coefficient(Re, air_values[point][SCALAR_THETA]);
            for (d = 0; d < 3; d++)
            {
                f_a[d] = c_a * p_dyn * multiplier * yarn_tangent[point][d];
            }

            /* Calculate transversal drag force on yarn */
            c_td = get_transversal_coefficient(Re, air_values[point][SCALAR_THETA]);
            for (d = 0; d < 3; d++)
            {
                f_drag[d] = c_td * p_dyn * e_drag[d];
            }
        }
        else
        {
            for (d = 0; d < 3; d++)
            {
                e_v[d] = 0.0;
                e_drag[d] = 0.0;
                f_a[d] = 0.0;
                f_drag[d] = 0.0;
            }
        }
        /* Calculate normal pressure force on yarn */
        for (d = 0; d < 3; d++)
        {
            grad_p[d] = air_values[point][SCALAR_PX+d];
        }
        dp = get_inner_product(yarn_tangent[point], grad_p);
        for (d = 0; d < 3; d++)
        {
            f_pres[d] = (grad_p[d] - yarn_tangent[point][d]*dp) * (-M_PI * pow(YARN_DIAMETER, 2.0)/4.0);
            yarn_forces[point][d] = f_a[d] + f_drag[d] + f_pres[d];
        }
    }
#endif /* RP_NODE */
}


  /*----------------*/
 /* store_traction */
/*----------------*/


DEFINE_ON_DEMAND(store_traction)
{
	/* Send coordinates from compute node 0 */
	node_to_host_real(&yarn_forces[0][0], NYARNPOINTS*3);

	/* Write coordinates on host */
#if RP_HOST
	int point, d;
    timestep = RP_Get_Integer("udf/timestep");
	char output_file_name[256];
	FILE *output;

	sprintf(output_file_name, "traction_timestep%i.dat", timestep);
	if (NULLP(output = fopen(output_file_name, "w"))) {
        Error("\nUDF-error: Unable to open %s for writing\n", output_file_name);
        exit(1);
    }
    fprintf(output, "%27s %27s %27s  %10s\n","x-force [N/m]", "y-force [N/m]", "z-force [N/m]", "unique-ids");
	for (point = 0; point < NYARNPOINTS; point++){
	    for (d = 0; d < 3; d++) {
	        fprintf(output, "%27.17e ", yarn_forces[point][d]);
	    }
		fprintf(output, " %10d\n", point);
	}
	fclose(output);
#endif /* RP_HOST */

    if (myid == 0) {printf("\nFinished UDF store_traction\n"); fflush(stdout);}

}


  /*------------------*/
 /* store_velocities */
/*------------------*/


DEFINE_ON_DEMAND(store_velocities)
{
	/* Send velocities from compute node 0 */
	node_to_host_real(&air_values[0][0], NYARNPOINTS*NSCALARS);
	node_to_host_real(&yarn_velocities[0][0], NYARNPOINTS*3);

	/* Write velocities on host */
#if RP_HOST
	int point, d;
    timestep = RP_Get_Integer("udf/timestep");
	char output_file_name[256];
	FILE *output;

	sprintf(output_file_name, "air_values_timestep%i.dat", timestep);
	if (NULLP(output = fopen(output_file_name, "w"))) {
        Error("\nUDF-error: Unable to open %s for writing\n", output_file_name);
        exit(1);
    }
    fprintf(output, "%27s %27s %27s %27s %27s %27s %27s %27s %27s  %10s\n","x-velocity [m/s]", "y-velocity [m/s]", "z-velocity [m/s]", "theta [rad]", "dp/dx [Pa/m]", "dp/dy [Pa/m]", "dp/dz [Pa/m]", "rho [kg/m³]", "µ [Pa s]",  "unique-ids");
	for (point = 0; point < NYARNPOINTS; point++)
	{
	    for (d = 0; d < 3; d++)
	    {
		    fprintf(output, "%27.17e ", air_values[point][SCALAR_U+d]);
	    }
	    fprintf(output, "%27.17e ", air_values[point][SCALAR_THETA]);
	    for (d = 0; d < 3; d++)
	    {
		    fprintf(output, "%27.17e ", air_values[point][SCALAR_PX+d]);
	    }
	    fprintf(output, "%27.17e ", air_values[point][SCALAR_R]);
	    fprintf(output, "%27.17e ", air_values[point][SCALAR_MU]);
		fprintf(output, " %10d\n", point);
	}
	fclose(output);

	sprintf(output_file_name, "yarn_velocities_timestep%i.dat", timestep);
	if (NULLP(output = fopen(output_file_name, "w"))) {
        Error("\nUDF-error: Unable to open %s for writing\n", output_file_name);
        exit(1);
    }
    fprintf(output, "%27s %27s %27s  %10s\n","x-velocity [m/s]", "y-velocity [m/s]", "z-velocity [m/s]", "unique-ids");
	for (point = 0; point < NYARNPOINTS; point++)
	{
	    for (d = 0; d < 3; d++)
	    {
		    fprintf(output, "%27.17e ", yarn_velocities[point][d]);
	    }
		fprintf(output, " %10d\n", point);
	}
	fclose(output);
#endif /* RP_HOST */

    if (myid == 0) {printf("\nFinished UDF store_velocities\n"); fflush(stdout);}
}


  /*------------------*/
 /* read_coordinates */
/*------------------*/


DEFINE_ON_DEMAND(read_coordinates)
{
#if RP_HOST
    timestep = RP_Get_Integer("udf/timestep");
#endif /* RP_HOST */
    host_to_node_int_1(timestep);

    /* Read yarn coordinates, find in domain, set yarn velocities */
    char filename[256];
    sprintf(filename, "coordinates_update_timestep%i.dat", timestep);
    read_yarn_points(filename);
    find_cell_at_yarn_points(yarn_points, yarn_coordinates);
    set_yarn_velocities();

    if (myid == 0) {printf("\nFinished UDF read_coordinates\n"); fflush(stdout);}
}


  /*---------------*/
 /* increase_time */
/*---------------*/


DEFINE_ON_DEMAND(increase_time)
{
/* Update yarn coordinates from the previous timestep before progressing to the new timestep */
#if RP_NODE
    int point, d;
    for (point = 0; point < NYARNPOINTS; point++)
    {
        for (d = 0; d < 3; d++)
        {
            yarn_coordinates_old[point][d] = yarn_coordinates[point][d];
        }
    }
#endif /* RP_NODE */

    /* Send coordinates from compute node 0 */
	node_to_host_real(&yarn_coordinates_old[0][0], NYARNPOINTS*3);

    if (myid == 0) {printf("\nFinished UDF increase_time\n"); fflush(stdout);}
}


  /*----------------------*/
 /* store_coordinates_id */
/*----------------------*/

DEFINE_ON_DEMAND(store_coordinates_id)
{
	/* Write coordinates and node id's on host */
#if RP_HOST
	int point, d;
    timestep = RP_Get_Integer("udf/timestep");
	char output_file_name[256];
	FILE *output;

	sprintf(output_file_name, "nodes_timestep%i.dat", timestep);

	if (NULLP(output = fopen(output_file_name, "w"))) {
        Error("\nUDF-error: Unable to open %s for writing\n", output_file_name);
        exit(1);
    }

	fprintf(output,  "%27s %27s %27s  %10s\n", "x-coordinate", "y-coordinate", "z-coordinate", "unique-ids");

	for (point = 0; point < NYARNPOINTS; point++)
	{
	    for (d = 0; d < 3; d++)
	    {
            fprintf(output, "%27.17e ", yarn_coordinates[point][d]);
        }
        fprintf(output, "%10d\n", point);
	}
	fclose(output);
#endif /* RP_HOST */

	if (myid == 0) {printf("\nFinished UDF store_coordinates_id\n"); fflush(stdout);}
}


  /*-------------*/
 /* set_sources */
/*-------------*/


DEFINE_ON_DEMAND(set_source)
{
#if RP_NODE
    /* Calculate new yarn forces */
    calculate_air_velocity_density_yarn_orientation();
    calculate_yarn_forces();
#endif /* RP_NODE */
}