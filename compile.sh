#!/bin/sh
# 编译选项：静态链接 dida.exe（依赖尽量 .a）；oneDNN 仍只认 DNNL_ROOT，把 libdnnl.a 放在该目录 lib/ 或 lib64/
# 默认 0；改为 1 或 ON，或 export DIDA_BUILD_STATIC_LIB=1
# DIDA_BUILD_STATIC_LIB=1
: "${DIDA_BUILD_STATIC_LIB:=0}"

DIDAROOT=$PWD
build_dir=build
threads=24

# 如果传入第一个参数，优先用它设置DIDA_PLATFORM，否则用环境变量
if [[ -n "$1" ]]; then
  DIDA_PLATFORM=$1
else
  DIDA_PLATFORM=${DIDA_PLATFORM:-}
fi

# 检查DIDA_PLATFORM是否定义且非空
source ./check.sh

if [[ "$DIDA_PLATFORM" == "x86" ]]; then
  export CC=mpiicx
  export CXX=mpiicpx
  export FC=mpiifx
  # AddressSanitizer：ENABLE_ASAN=1 时打开（仅对 dida.exe 与 da/fengwu 静态库，不用于 libperlin.so，避免 DSO 链接错误）
  if [[ -n "${ENABLE_ASAN}" ]] && [[ "${ENABLE_ASAN}" != "0" ]]; then
    export CFLAGS="-g -O1"
    export CXXFLAGS="-g -O1"
    export FFLAGS="-assume byterecl -qopenmp -g -O1"
    echo "AddressSanitizer enabled (ENABLE_ASAN=$ENABLE_ASAN), pass -DENABLE_ASAN=ON to cmake"
  else
    export CFLAGS="-g -O3"
    export CXXFLAGS="-g -O3"
    export FFLAGS="-assume byterecl -qopenmp -g -O3"
  fi
  export NUMA_ROOT=/apps/support/intel_spr_rocky8.9/spack/0.22.0/opt/spack/linux-rocky8-icelake/gcc-8.5.0/numactl-2.0.14-5u4wdjaronlwnarutc3kvb4qgwl3emdb
  export DNNL_ROOT=/apps/support/intel_spr_rocky8.9/oneapi/2024.2.0/dnnl/2024.2
elif [[ "$DIDA_PLATFORM" == "kp" ]]; then
  export CC=mpicc
  export CXX=mpicxx
  export FC=mpifort
  export FFLAGS="-fopenmp -ffree-line-length-none -fallow-argument-mismatch"
elif [[ "$DIDA_PLATFORM" == "sw" ]]; then
  export CC=mpicc
  export CXX=mpicxx
  export FC=mpif90
else
  echo "Unknown DIDA_PLATFORM: $DIDA_PLATFORM"
  exit 1
fi

echo "Set compilers for DIDA_PLATFORM: $DIDA_PLATFORM"
echo "CC=$CC"
echo "CXX=$CXX"
echo "FC=$FC"

### compile ######################################
if [[ -d ${DIDAROOT}/$build_dir ]]; then
  cd ${DIDAROOT}/$build_dir
  make -j $threads

else
### compile ######################################
  echo ' '
  echo ======================================================================
  echo  compile process for whole dida system start.
  echo ======================================================================

  if [[ -d ${DIDAROOT}/$build_dir ]]; then
    rm -r ${DIDAROOT}/$build_dir
  fi
  mkdir ${DIDAROOT}/$build_dir
  cd ${DIDAROOT}/$build_dir
  CMAKE_EXTRA=""
  if [[ "$DIDA_PLATFORM" == "x86" ]]; then
    # FengWu (DA/NN): NUMA、oneDNN；x86 下 layernorm 走 oneDNN，必须启用并链接 libdnnl
    [[ -n "$NUMA_ROOT" ]] && CMAKE_EXTRA="$CMAKE_EXTRA -DNUMA_ROOT=$NUMA_ROOT"
    if [[ -n "$DNNL_ROOT" ]]; then
      CMAKE_EXTRA="$CMAKE_EXTRA -DDNNL_ROOT=$DNNL_ROOT -DUSE_ONEDNN=ON"
    fi
    [[ -n "${ENABLE_ASAN}" ]] && [[ "${ENABLE_ASAN}" != "0" ]] && CMAKE_EXTRA="$CMAKE_EXTRA -DENABLE_ASAN=ON"
  elif [[ "$DIDA_PLATFORM" == "kp" ]]; then
    # FengWu (DA/NN) 920F: 与 fengwu_inference-C2/scripts/C2_gcc_build.sh 一致
    [[ -n "$NUMA_ROOT" ]]    && CMAKE_EXTRA="$CMAKE_EXTRA -DNUMA_ROOT=$NUMA_ROOT"
    [[ -n "$DNNL_ROOT" ]]    && CMAKE_EXTRA="$CMAKE_EXTRA -DDNNL_ROOT=$DNNL_ROOT"
    [[ -n "$DNNL_LIB_DIR" ]] && CMAKE_EXTRA="$CMAKE_EXTRA -DDNNL_LIB_DIR=$DNNL_LIB_DIR"
    [[ -n "$CBLAS_LIBRARY" ]] && [[ -e "$CBLAS_LIBRARY" ]] && CMAKE_EXTRA="$CMAKE_EXTRA -DCBLAS_LIBRARY=$CBLAS_LIBRARY"
    [[ -n "$KSVML_ROOT" ]]   && [[ -d "$KSVML_ROOT" ]]    && CMAKE_EXTRA="$CMAKE_EXTRA -DKSVML_ROOT=$KSVML_ROOT"
    [[ -n "$KML_ROOT" ]]     && [[ -d "$KML_ROOT" ]]      && CMAKE_EXTRA="$CMAKE_EXTRA -DKML_ROOT=$KML_ROOT"
    CMAKE_EXTRA="$CMAKE_EXTRA -DUSE_ONEDNN=${USE_ONEDNN:-ON}"
  fi
  if [[ "${DIDA_BUILD_STATIC_LIB}" == "1" || "${DIDA_BUILD_STATIC_LIB}" == "ON" ]]; then
    CMAKE_EXTRA="$CMAKE_EXTRA -DDIDA_BUILD_STATIC_LIB=ON"
    echo "DIDA_BUILD_STATIC_LIB=ON (static deps; oneDNN: DNNL_ROOT/lib or lib64/libdnnl.a)"
  fi
  cmake .. -DDIDA_PLATFORM=$DIDA_PLATFORM $CMAKE_EXTRA
  make -j $threads

  echo ' '
  echo ======================================================================
  echo  compile process for whole dida system complete.
  echo ======================================================================
fi

if [ -e dida.exe ]; then
  echo '     'dida.exe created!
else
  echo '     'dida.exe NOT created!
fi
sleep 1

