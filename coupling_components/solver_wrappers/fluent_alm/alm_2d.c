/* 2D axisymmetric, one-way coupling. */
#include "alm_common.h"

void calculate_air_velocity_density_yarn_orientation(void)
{
    sample_one_way_flow();
}

DEFINE_ON_DEMAND(set_source)
{
#if RP_NODE
    calculate_air_velocity_density_yarn_orientation();
    calculate_yarn_forces();
#endif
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