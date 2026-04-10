#ifndef NOISE_H
#define NOISE_H

float noise3(float x, float y, float z, const int repeatx, const int repeaty, const int repeatz, const int base);
float fbm_noise3(float x, float y, float z, int octaves, float persistence, int base);
             
#endif
