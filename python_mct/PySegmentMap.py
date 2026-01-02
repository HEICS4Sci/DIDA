import mpi4py.MPI as MPI
import numpy as np

class SegmentMap():
    def __init__(self) -> None:
        self.SegStart : list[int]= []
        self.SegLength : list[int] = []
        self.SegPe : list[int] = [] #Global Process Rank， Global !!!
        self.MapComm : MPI.Comm = MPI.COMM_WORLD
        self.CompId : int = 0
        self.GlobalMapSize : int = 0
        self.LocalMapSize : int = 0
        self.ngseg : int = 0
        self.nlseg : int = 0
        self.GSegStart : np.ndarray = np.empty([1])
        self.GSegLength : np.ndarray = np.empty([1])
        self.GSegPE : np.ndarray = np.empty([1])

    def GetGlobalSize(self) -> int:
        return self.GlobalMapSize
    
    def GetLocalSize(self) -> int:
        return self.LocalMapSize

    def Getnlseg(self, id:int) -> int:
        res = 0
        for i in range(self.ngseg):
            if (self.GSegPE[i] == id):
                res = res + 1
        return res
    
    def Getlsize(self, id:int) -> int:
        res = 0
        for i in range(self.ngseg):
            if (self.GSegPE[i] == id):
                res = res + self.GSegLength[i]
        return res

def MapInit(start, length, mycomm, gsize, myid) -> SegmentMap:
    res = SegmentMap()
    res.SegStart = start
    res.SegLength = length
    res.GlobalMapSize = gsize
    res.MapComm = mycomm
    res.CompId = myid
    Localrk = res.MapComm.Get_rank()
    Localsz = res.MapComm.Get_size()

    for i in range(len(start)):
        res.SegPe.append(Localrk)

    res.nlseg = len(res.SegStart)
    sbuf = np.array([res.nlseg], dtype='i')
    rbuf = None
    recvcnt = None
    disp = None
    GlobalStart = None
    GlobalLength = None
    GlobalPE = None

    # get global segment num
    if Localrk == 0:
        rbuf = np.empty([Localsz], dtype='i')
    res.MapComm.Gather([sbuf, MPI.INT], [rbuf, MPI.INT], 0)
    if Localrk == 0:
        disp = np.empty([Localsz], dtype='i')
        recvcnt = np.empty([Localsz], dtype='i')
        disp[0] = 0
        recvcnt[0] = rbuf[0]
        ngseg = rbuf[0]
        for i in range(1, Localsz):
            disp[i] = disp[i-1] + rbuf[i-1]
            recvcnt[i] = rbuf[i]
            ngseg = ngseg + rbuf[i]
        GlobalStart = np.empty([ngseg], dtype='i8')
        GlobalLength = np.empty([ngseg], dtype='i8')
        GlobalPE = np.empty([ngseg], dtype='i')
        res.ngseg = ngseg
    else:
        res.ngseg = 0
    
    segnp = np.empty([1], dtype='i')
    if Localrk == 0:
        segnp[0] = res.ngseg
    res.MapComm.Bcast([segnp, 1, MPI.INT], root=0)
    if Localrk != 0:
        res.ngseg = segnp[0]

    # get global segments
    res.GSegStart = np.empty([res.ngseg], dtype='i8')
    sbuf = np.array(res.SegStart, dtype='i8')
    res.MapComm.Gatherv([sbuf, MPI.LONG_LONG], [GlobalStart, recvcnt, disp, MPI.LONG_LONG], 0)
    if Localrk == 0:
        res.GSegStart = GlobalStart
    res.MapComm.Bcast([res.GSegStart, res.ngseg, MPI.LONG_LONG], root=0)
    
    res.GSegLength = np.empty([res.ngseg], dtype='i8')
    sbuf = np.array(res.SegLength, dtype='i8')
    res.MapComm.Gatherv([sbuf, MPI.LONG_LONG], [GlobalLength, recvcnt, disp, MPI.LONG_LONG], 0)
    if Localrk == 0:
        res.GSegLength = GlobalLength
    res.MapComm.Bcast([res.GSegLength, res.ngseg, MPI.LONG_LONG], root=0)
    
    res.GSegPE = np.empty([res.ngseg], dtype='i')
    sbuf = np.array(res.SegPe, dtype='i')
    res.MapComm.Gatherv([sbuf, MPI.INT], [GlobalPE, recvcnt, disp, MPI.INT], 0)
    if Localrk == 0:
        res.GSegPE = GlobalPE
    res.MapComm.Bcast([res.GSegPE, res.ngseg, MPI.INT], root=0)
    
    return res
