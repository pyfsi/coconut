#ifndef ALM_COMMON_H
#define ALM_COMMON_H
#include "udf.h"
#include "cxndsearch.h"
#include <math.h>
#include <stdio.h>
#include <float.h>

/* Substituted by the Python master script. */
#define NYARNPOINTS |NYARNPOINTS|
#define YARN_DIAMETER |YARN_DIAMETER|
#define DELTA_T |DELTA_T|
#define UNSTEADY |UNSTEADY|
#define P_ATM |P_ATM|
#define T_ATM |T_ATM|
#define TWO_WAY_COUPLING |TWO_WAY_COUPLING|
#define G_EPS |G_EPS|
#define N_CIRC_S |N_CIRC_S|
#define R 287.05
#if RP_2D && TWO_WAY_COUPLING
#error "Two-way coupling is supported only for 3D Fluent"
#endif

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
#define MAX_NEIGHBOURS (RP_3D ? 6 : 4)
#define UDMI_FMAG 0
#define UDMI_SX 1
#define UDMI_SY 2
#define UDMI_SZ 3

typedef struct neighbour_cell_struct {
    cxboolean active;
    cell_t cell;
    Thread *cell_thread;
    real inv_dist;
} Neighbour_Cell;

typedef struct yarn_point_struct {
    int partition;
    Neighbour_Cell neighbours[MAX_NEIGHBOURS];
    cell_t cell;
    Thread *cell_thread;
    cxboolean found;
    cxboolean active;
    real inv_dist, inv_dist_sum;

#if RP_3D
    real vs_w[N_CIRC_S+1];
#endif /* RP_3D */

} Yarn_Point;

Yarn_Point yarn_points[NYARNPOINTS];
real yarn_coordinates[NYARNPOINTS][3];
real yarn_coordinates_old[NYARNPOINTS][3];
real yarn_tangent[NYARNPOINTS][3];
real yarn_velocities[NYARNPOINTS][3];
real yarn_forces[NYARNPOINTS][3];
real air_values[NYARNPOINTS][NSCALARS];

cxboolean check_domain;
real domain_start_p[3];
real domain_start_n[3];
real domain_end_p[3];
real domain_end_n[3];

int timestep = 0;

/* Always 3D, regardless of Fluent mesh dimensionality. */
real vec_dot(const real a[3], const real b[3])
{
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
real vec_norm(const real a[3])
{
    return sqrt(vec_dot(a,a));
}

/* Defined separately for 2D axisymmetric and 3D Fluent meshes. */
void calculate_air_velocity_density_yarn_orientation(void);

/* Checks whether a point falls inside the prescribed domain boundaries (specified in domain_boundaries.dat) */
cxboolean is_point_in_domain(real xyz[3])
{
    int d;
    real start_dist = 0.0;
    real end_dist = 0.0;

    for (d = 0; d < 3; d++)
    {
        start_dist += (xyz[d] - domain_start_p[d]) * domain_start_n[d];
        end_dist += (xyz[d] - domain_end_p[d]) * domain_end_n[d];
    }

    return (start_dist <= 0.0 && end_dist <= 0.0);
}

/* Common cell search: only the mesh-space projection is dimension-dependent. */
void find_cell_at_yarn_points(Yarn_Point points[NYARNPOINTS], real xyz[NYARNPOINTS][3])
{
#if RP_NODE
    static ND_Search *table=NULL;
    CX_Cell_Id *hit;
    cell_t cell,other;
    face_t face;
    Thread *ct,*ot,*ft;
    real pos[ND_ND],center[ND_ND],dist[ND_ND],length,sum;
    int point,n;
    for(point=0;point<NYARNPOINTS;point++) {
        points[point].active= check_domain? is_point_in_domain(xyz[point]) : TRUE;
        points[point].found=FALSE;
        points[point].partition=-1;
        for(n=0;n<MAX_NEIGHBOURS;n++) points[point].neighbours[n].active=FALSE;
    }

    table=CX_Start_ND_Point_Search(table,TRUE,-1);
    for(point=0;point<NYARNPOINTS;point++) {
        if(!points[point].active) continue;
        pos[0]=xyz[point][0];
#if RP_2D
        pos[1]=hypot(xyz[point][1],xyz[point][2]);
#else
        pos[1]=xyz[point][1]; pos[2]=xyz[point][2];
#endif
        hit=CX_Find_Cell_With_Point(table,pos,0.0);
        if(!hit) continue;
        points[point].found=TRUE;
        cell=RP_CELL(hit);ct=RP_THREAD(hit);
        if(C_NFACES(cell,ct)>MAX_NEIGHBOURS)
            Error("UDF-error: cell %i has %i faces (maximum %i)\n",cell,C_NFACES(cell,ct),MAX_NEIGHBOURS);
        if(myid!=C_PART(cell,ct)) continue;
        points[point].partition=myid;
        points[point].cell=cell;
        points[point].cell_thread=ct;
        C_CENTROID(center,cell,ct);
        NV_VV(dist,=,pos,-,center);
        length=NV_MAG(dist);
        if(length<=DBL_EPSILON) {
            points[point].inv_dist=1.0;
            points[point].inv_dist_sum=1.0;
            continue;
        }
        points[point].inv_dist=1.0/length;
        sum=points[point].inv_dist;
        c_face_loop(cell,ct,n) {
            face=C_FACE(cell,ct,n);
            ft=C_FACE_THREAD(cell,ct,n);
            if(BOUNDARY_FACE_THREAD_P(ft)) continue;
            if(F_C0(face,ft)==cell && THREAD_T0(ft)==ct) {
                other=F_C1(face,ft);ot=THREAD_T1(ft);
            } else {
                other=F_C0(face,ft);ot=THREAD_T0(ft);
            }
            points[point].neighbours[n].active=TRUE;
            points[point].neighbours[n].cell=other;
            points[point].neighbours[n].cell_thread=ot;
            C_CENTROID(center,other,ot);
            NV_VV(dist,=,pos,-,center);
            length=NV_MAG(dist);
            points[point].neighbours[n].inv_dist=1.0/length;
            sum+=1.0/length;
        }
        points[point].inv_dist_sum=sum;
    }
    table=CX_End_ND_Point_Search(table);
    for(point=0;point<NYARNPOINTS;point++) {
        points[point].partition=PRF_GIHIGH1(points[point].partition);
        points[point].found=PRF_GBOR1(points[point].found);
        if(!points[point].found) points[point].partition=point%compute_node_count;
    }
#endif
}

/* Shared inverse distance weighted sampling: Fluent mesh vectors use ND_ND; yarn data are 3D. */
void add_flow_variables(cell_t cell,Thread *ct,real weight,real velocity[3],real gradient[3],real *rho,real *mu)
{
#if RP_NODE
    *rho+=weight*C_R(cell,ct);
    *mu+=weight*C_MU_L(cell,ct);
    velocity[0]+=weight*C_U(cell,ct);
    velocity[1]+=weight*C_V(cell,ct);
    gradient[0]+=weight*C_P_RG(cell,ct)[0];
    gradient[1]+=weight*C_P_RG(cell,ct)[1];
#if RP_3D
    velocity[2]+=weight*C_W(cell,ct);
    gradient[2]+=weight*C_P_RG(cell,ct)[2];
#endif
#endif
}

void inverse_distance_interpolation(int point,real velocity[3],real gradient[3])
{
#if RP_NODE
    int n,d;
    real rho=0.0,mu=0.0,w;
    Yarn_Point *yp=&yarn_points[point];
    for(d=0;d<3;d++){velocity[d]=0.0;gradient[d]=0.0;}
    w=yp->inv_dist/yp->inv_dist_sum;
    add_flow_variables(yp->cell,yp->cell_thread,w,velocity,gradient,&rho,&mu);
    for(n=0;n<MAX_NEIGHBOURS;n++) if(yp->neighbours[n].active){
        Neighbour_Cell *nb=&yp->neighbours[n];
        w=nb->inv_dist/yp->inv_dist_sum;
        add_flow_variables(nb->cell,nb->cell_thread,w,velocity,gradient,&rho,&mu);
    }
#if RP_2D
    {
        real radius=hypot(yarn_coordinates[point][1],yarn_coordinates[point][2]);
        if(radius>DBL_EPSILON){
            real vr=velocity[1],pr=gradient[1];
            velocity[1]=vr*yarn_coordinates[point][1]/radius;
            velocity[2]=vr*yarn_coordinates[point][2]/radius;
            gradient[1]=pr*yarn_coordinates[point][1]/radius;
            gradient[2]=pr*yarn_coordinates[point][2]/radius;
        } else {velocity[1]=velocity[2]=0.0;gradient[1]=gradient[2]=0.0;}
    }
#endif
    air_values[point][SCALAR_R]=rho;
    air_values[point][SCALAR_MU]=mu;
    for(d=0;d<3;d++) air_values[point][SCALAR_PX+d]=gradient[d];
#endif
}

void set_ambient_conditions(int point)
{
    int d;
    air_values[point][SCALAR_R]=P_ATM/(R*T_ATM);
    air_values[point][SCALAR_MU]=0.000001458*pow(T_ATM,1.5)/(T_ATM+110.56);
    for(d=0;d<3;d++){
        air_values[point][SCALAR_PX+d]=0.0;
        air_values[point][SCALAR_U+d]=-yarn_velocities[point][d];
    }
}

void set_flow_angle(int point)
{
    real velocity[3],nv,nt,c;
    int d;
    for(d=0;d<3;d++) velocity[d]=air_values[point][SCALAR_U+d];
    nv=vec_norm(velocity);nt=vec_norm(yarn_tangent[point]);
    if(nv<=DBL_EPSILON || nt<=DBL_EPSILON) c=0.0;
    else c=vec_dot(velocity,yarn_tangent[point])/(nv*nt);
    air_values[point][SCALAR_THETA]=acos(fmax(-1.0,fmin(1.0,c)));
}

void sample_one_way_flow(void)
{
#if RP_NODE
    int point,d,n;
    real velocity[3],gradient[3],work[NYARNPOINTS*NSCALARS];
    for(n=0;n<NYARNPOINTS*NSCALARS;n++)work[n]=0.0;
    for(point=0;point<NYARNPOINTS;point++){
        for(n=0;n<NSCALARS;n++)air_values[point][n]=0.0;
        if(myid!=yarn_points[point].partition)continue;
        if(!yarn_points[point].active)continue;
        if(yarn_points[point].found){
            inverse_distance_interpolation(point,velocity,gradient);
            for(d=0;d<3;d++)air_values[point][SCALAR_U+d]=velocity[d]-yarn_velocities[point][d];
        } else set_ambient_conditions(point);
        set_flow_angle(point);
    }
    PRF_GRSUM(&air_values[0][0],NYARNPOINTS*NSCALARS,work);
#endif
}

void read_yarn_points(char file_name[256])
{
#if RP_HOST
    FILE *input;
    int n_points, point, d;
    real mag;

    if (NULLP(input = fopen(file_name, "r")))
    {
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
        mag = vec_norm(yarn_tangent[point]);
        if (mag <= DBL_EPSILON)
        {
            Error("UDF-error: Zero-length tangent at yarn point %i\n", point);
            exit(1);
        }
        for (d=0; d<3; d++)
        {
            yarn_tangent[point][d] /= mag;
        }
    }
    fclose(input);

    if (NNULLP(input = fopen("domain_boundaries.dat", "r")))
    {
        check_domain = TRUE;
        for (d = 0; d < 12; d++)
        {
            int result;

            if (d < 3)
                result = fscanf(input, "%lf", &domain_start_p[d]);
            else if (d < 6)
                result = fscanf(input, "%lf", &domain_start_n[d-3]);
            else if (d < 9)
                result = fscanf(input, "%lf", &domain_end_p[d-6]);
            else
                result = fscanf(input, "%lf", &domain_end_n[d-9]);

            if (result != 1)
            {
                fclose(input);
                Error("UDF-error: Invalid domain_boundaries.dat (expected 12 values)\n");
            }
        }
        fclose(input);
    } else check_domain = FALSE;

#endif /* RP_HOST */

    host_to_node_real(&yarn_coordinates[0][0], 3*NYARNPOINTS);
    host_to_node_real(&yarn_tangent[0][0], 3*NYARNPOINTS);
    host_to_node_int_1(check_domain);
    if (check_domain) {
        host_to_node_real(&domain_start_p[0], 3);
        host_to_node_real(&domain_start_n[0], 3);
        host_to_node_real(&domain_end_p[0], 3);
        host_to_node_real(&domain_end_n[0], 3);
    }
}

void set_yarn_velocities(void)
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

void calculate_yarn_forces(void)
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

        /* If actuator point falls outside of prescribed domain boundaries: stick with zero force */
        if (!yarn_points[point].active) continue;

        /* Avoid NaN values at zero velocity */
        mag = vec_norm(velocity);
        if (mag > DBL_EPSILON)
        {
            for (d = 0; d < 3; d++)
            {
                e_v[d] = velocity[d]/mag;
            }
            dp = vec_dot(e_v, yarn_tangent[point]);
            for (d = 0; d < 3; d++)
            {
                e_drag[d] = e_v[d] - yarn_tangent[point][d]*dp;
            }
            mag = vec_norm(e_drag);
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
            if (vec_dot(e_v, yarn_tangent[point]) >= 0.)
            {
                multiplier = 1.;
            }
            else
            {
                multiplier = -1.;
            }

            /* Calculate flow values */
            mag = vec_norm(velocity);
            Re = air_values[point][SCALAR_R] * mag * YARN_DIAMETER / air_values[point][SCALAR_MU];
            p_dyn = 0.5 * air_values[point][SCALAR_R] * pow(mag, 2.0) * YARN_DIAMETER;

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
        dp = vec_dot(yarn_tangent[point], grad_p);
        for (d = 0; d < 3; d++)
        {
            f_pres[d] = (grad_p[d] - yarn_tangent[point][d]*dp);
#if RP_3D
            if (TWO_WAY_COUPLING && G_EPS > 0.0 && vec_norm(velocity) > DBL_EPSILON)
	        {
                f_pres[d] += f_drag[d]/(M_PI*G_EPS*G_EPS);
                f_pres[d] /= (1.0 + pow(YARN_DIAMETER/(2.0*G_EPS),2.0));
            }
#endif /* RP_3D */
            f_pres[d] *= (-M_PI * pow(YARN_DIAMETER, 2.0)/4.0);
            yarn_forces[point][d] = f_a[d] + f_drag[d] + f_pres[d];
        }
    }
#endif /* RP_NODE */
}

void store_traction_func(void)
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

void store_velocities_func(void)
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

void read_coordinates_func(void)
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

void increase_time_func(void)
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

void store_coordinates_id_func(void)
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
#endif /* ALM_COMMON_H */
