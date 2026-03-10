#ifndef PERLIN_SPHERE_H
#define PERLIN_SPHERE_H

void generate_members_(
    float* input_field,
    float* std_field,
    float* output_bundles,
    int num_members,
    int num_lev,
    int num_lon,
    int num_lat,
    int octaves,
    float persistence,
    float amplitude,
    float stretch,
    int task_id
);

void generate_noise_ensemble(
    float* output,
    int num_lat,
    int num_lon,
    int octaves,
    float persistence,
    int base_seed,
    float stretch,
    int roll_move
);

#endif
