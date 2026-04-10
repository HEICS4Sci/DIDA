"""
MCT 内部实数 MPI 通信精度配置。
支持单精度（real(4)）或双精度（real(8)），需与 Fortran 侧 MCT/AttrVect 及应用数组一致。
"""
import mpi4py.MPI as MPI
import numpy as np

# 默认双精度（与 Fortran MCT 双精度版本一致）
_mct_mpi_real = MPI.DOUBLE
_mct_np_dtype = np.float64


def set_mct_realkinds(kind: str) -> None:
    """
    设置 MCT 内部实数 MPI 通信与 AttrVect rVal 的精度。

    Parameters
    ----------
    kind : str
        'single' 或 'float32'：单精度（MPI.FLOAT, np.float32）
        'double' 或 'float64'：双精度（MPI.DOUBLE, np.float64）
    """
    global _mct_mpi_real, _mct_np_dtype
    k = kind.strip().lower()
    if k in ("single", "float32"):
        _mct_mpi_real = MPI.FLOAT
        _mct_np_dtype = np.float32
    elif k in ("double", "float64"):
        _mct_mpi_real = MPI.DOUBLE
        _mct_np_dtype = np.float64
    else:
        raise ValueError(
            f"set_mct_realkinds: kind must be 'single'/'float32' or 'double'/'float64', got {kind!r}"
        )


def get_mct_mpi_real():
    """返回当前配置的 MPI 实数类型（MPI.FLOAT 或 MPI.DOUBLE）。"""
    return _mct_mpi_real


def get_mct_np_dtype():
    """返回当前配置的 NumPy 实数 dtype（np.float32 或 np.float64）。"""
    return _mct_np_dtype
