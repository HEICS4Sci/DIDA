#!/bin/sh
MINIDIDAROOT=$PWD
build_dir=build
threads=24

# 如果传入第一个参数，优先用它设置DIDA_PLATFORM，否则用环境变量
if [[ -n "$1" ]]; then
  DIDA_PLATFORM=$1
else
  DIDA_PLATFORM=${DIDA_PLATFORM:-}
fi

# 检查DIDA_PLATFORM是否定义且非空
echo "Compile dida first before minidida!!!"

source ../check.sh

if [[ "$DIDA_PLATFORM" == "x86" ]]; then
  export CC=mpiicc
  export CXX=mpiicpc
  export FC=mpiifort
  export FFLAGS="-assume byterecl -qopenmp"
elif [[ "$DIDA_PLATFORM" == "kp" ]]; then
  export CC=mpicc
  export CXX=mpicxx
  export FC=mpifort
  # export FC=mpifort
  # export FFLAGS="-fcheck=bounds -fopenmp"
  export FFLAGS="-fopenmp"
  # export FFLAGS="-v -fopenmp"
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
if [[ -d ${MINIDIDAROOT}/$build_dir ]]; then
  cd ${MINIDIDAROOT}/$build_dir
  make -j $threads
else
### compile ######################################
  echo ' '
  echo ======================================================================
  echo  compile process for whole minidida system start.
  echo ======================================================================

  if [[ -d ${MINIDIDAROOT}/$build_dir ]]; then
    rm -r ${MINIDIDAROOT}/$build_dir
  fi
  mkdir ${MINIDIDAROOT}/$build_dir
  cd ${MINIDIDAROOT}/$build_dir
  cmake .. -DDIDA_PLATFORM=$DIDA_PLATFORM
  make -j $threads

  echo ' '
  echo ======================================================================
  echo  compile process for whole minidida system complete.
  echo ======================================================================
fi

if [ -e minidida.exe ]; then
  echo '     'minidida.exe created!
else
  echo '     'minidida.exe NOT created!
fi
sleep 1

