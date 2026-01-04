import mpi4py.MPI as MPI
import numpy as np

class MCTWorld:
    def __init__(self) -> None:
        self.MCTcomm : MPI.Comm = MPI.COMM_WORLD
        self.ncomps : int = 0
        self.grank : int = 0
        self.nProcs : np.ndarray = np.empty([1])
        self.Lid2Gid : np.ndarray = np.empty([1])

pyMCTWorld = MCTWorld()

def MCTWorldInit(ncomps: int, gComm: MPI.Comm, myComm: MPI.Comm, myid: int):
    Gid = gComm.Get_rank()
    Gsize = gComm.Get_size()
    Lid = myComm.Get_rank()
    Lsize = myComm.Get_size()

    nProcs = None

    #Gather Local Sizes
    # print ("mctworld_init", Lid, Gid, ncomps, flush=True)

    if Gid == 0:
        nProcs = np.empty([ncomps], dtype='i')
        req_lst = []
        sts_lst = []
        for i in range(ncomps):
            req_lst.append(gComm.Irecv([nProcs[i:i+1], 1, MPI.INT], MPI.ANY_SOURCE, tag=i+1))
            sts = MPI.Status()
            sts_lst.append(sts)

    sbuf = np.array([Lsize], dtype='i')
    if Lid == 0:
        gComm.Send([sbuf, 1, MPI.INT], 0, tag=myid)

    if Gid == 0:
        MPI.Request.Waitall(req_lst, sts_lst)
    
    #Gather map (Lid, Gid)

    if Gid == 0:
        Lid2Gid = np.empty([ncomps, Gsize], dtype='i')
        req_lst = []
        sts_lst = []
        for i in range(ncomps):
            req_lst.append(gComm.Irecv([Lid2Gid[i][0:nProcs[i]], nProcs[i], MPI.INT], MPI.ANY_SOURCE, tag=i+1))
            sts = MPI.Status()
            sts_lst.append(sts)

    Gid_buf = np.array([Gid], dtype='i')
    Gids = None
    if Lid == 0:
        Gids = np.empty([Lsize], dtype='i')
    myComm.Gather([Gid_buf, MPI.INT], [Gids, MPI.INT], 0)
    if Lid == 0:
        gComm.Send([Gids, Lsize, MPI.INT], 0, tag=myid)

    if Gid == 0:
        MPI.Request.Waitall(req_lst)
    
    #Bcast to all_process

    pyMCTWorld.grank = Gid
    pyMCTWorld.MCTcomm = gComm
    pyMCTWorld.ncomps = ncomps
    pyMCTWorld.nProcs = np.empty([ncomps], dtype='i')
    pyMCTWorld.Lid2Gid = np.empty([Gsize, ncomps], dtype='i')

    if Gid == 0:
        pyMCTWorld.nProcs = np.copy(nProcs)
        pyMCTWorld.Lid2Gid = np.copy(np.transpose(Lid2Gid))
    
    #print ('Python: MCTWorldInit before BCast ', ncomps, Gsize, flush=True)
    
    if Gid == 0:
        for i in range(Gsize-1):
            gComm.Send([pyMCTWorld.nProcs, ncomps, MPI.INT], i+1, tag=i+1)
        for i in range(Gsize-1):
            gComm.Send([pyMCTWorld.Lid2Gid, ncomps*Gsize, MPI.INT], i+1, tag=(i+1)*2)
    else:
        gComm.Recv([pyMCTWorld.nProcs, ncomps, MPI.INT], 0, tag=Gid)
        gComm.Recv([pyMCTWorld.Lid2Gid, ncomps*Gsize, MPI.INT],0, tag=Gid*2)
    
    #gComm.Bcast([pyMCTWorld.nProcs, ncomps, MPI.INT], 0)
    #gComm.Bcast([pyMCTWorld.Lid2Gid, ncomps*Gsize, MPI.INT], 0)