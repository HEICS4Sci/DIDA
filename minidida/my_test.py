import sys
import mpi4py.MPI as MPI
from python_mct.PyMCTWorld import MCTWorldInit

bias_rank = int(sys.argv[1])
gourp_root_rank = bias_rank
comm = MPI.COMM_WORLD
comm_rank = comm.Get_rank()
comm_size = comm.Get_size()

print("[fengwu] start Create_group", flush=True)
newGroup = comm.group.Excl([x for x in range(bias_rank)])
new_comm = comm.Create_group(newGroup)
print("[fengwu] end Create_group", flush=True)


def mct_init():
    print(
        "[fengwu] start mct init ",
        bias_rank,
        comm_rank,
        flush=True,
    )
    mct_rank = 2
    MCTWorldInit(mct_rank, comm, new_comm, mct_rank)
    print("[fengwu] end mct init ", comm_rank, flush=True)


if __name__ == "__main__":
    mct_init()
