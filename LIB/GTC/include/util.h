#pragma once
#include "gtc.h"
#include <cstdlib>
#include <cstring>
#include <vector>

#define MYS_DECL_LOCAL
#define MYS_ENABLE_DEBUG_TIMEOUT
// #define MYS_ENABLE_NUMA
#include <mys.h>

#ifndef GTC_CACHELINE_SIZE
#define GTC_CACHELINE_SIZE 128
#endif
