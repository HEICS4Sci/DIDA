import mpi4py.MPI as MPI
import numpy as np
from python_mct.PyMCTWorld import pyMCTWorld
from python_mct.PySegmentMap import SegmentMap
import gc

class Router():
    def __init__(self) -> None:
        self.comp1id : int = 0
        self.comp2id : int = 0
        self.nprocs : int = 0
        self.lAvsize : int = 0
        self.pe_list : np.ndarray = np.empty([1])
        self.num_segs : np.ndarray = np.empty([1])
        self.locsize : np.ndarray = np.empty([1])
        self.seg_offset : np.ndarray = np.empty([1])
        self.seg_starts : np.ndarray = np.empty([1])
        self.seg_lengths : np.ndarray = np.empty([1])


def RouterInit(otherid: int, myMap: SegmentMap, myComm: MPI.Comm) -> Router:
    res = Router()

    RemoteRootId = pyMCTWorld.Lid2Gid[0][otherid-1]
    MySegs = myMap.ngseg
    MyCompId = myMap.CompId

    Lid = myComm.Get_rank()

    rbuf = np.empty([1],dtype='i')

    #print ("python_remote_root", RemoteRootId)

    if Lid == 0:
        sbuf = np.array([MySegs], dtype='i')
        req = pyMCTWorld.MCTcomm.Irecv([rbuf, 1, MPI.INT], RemoteRootId, tag=1000+otherid+MyCompId)
        sts = MPI.Status()
        pyMCTWorld.MCTcomm.Send([sbuf, 1, MPI.INT], RemoteRootId, tag=1000+otherid+MyCompId)
        MPI.Request.Wait(req, sts)
    myComm.Bcast([rbuf, 1, MPI.INT], 0)
    RemoteSegs = rbuf[0]

    #print ("python_remote_segs", RemoteRootId, RemoteSegs)
    tlim = 10000000
    
    rbuf = np.empty([3*RemoteSegs], dtype='i8')
    if Lid == 0:
        sbuf = np.empty([3*MySegs], dtype='i8')
        sbuf[0:MySegs] = myMap.GSegStart
        sbuf[MySegs:2*MySegs] = myMap.GSegLength
        sbuf[2*MySegs:3*MySegs] = myMap.GSegPE

        # print ("python set")

        total_len = 3*RemoteSegs
        st = 1
        ed = tlim
        maplst = []
        idtags = 0
        while (1):
            idtags = idtags + 1
            if (st > total_len):
                break
            if (ed > total_len):
                ed = total_len
            maplst.append(pyMCTWorld.MCTcomm.Irecv([rbuf[st-1:ed], ed-st+1, MPI.LONG_LONG], RemoteRootId, tag=2000+otherid+MyCompId+idtags-1))
            st = ed + 1
            ed = st + tlim - 1
        
        pyMCTWorld.MCTcomm.Send([sbuf, 3*MySegs, MPI.LONG_LONG], RemoteRootId, tag=2000+otherid+MyCompId)
        MPI.Request.Waitall(maplst)
    total_len = 3*RemoteSegs
    st = 1
    ed = tlim
    while (1):
        if (st > total_len):
            break
        if (ed > total_len):
            ed = total_len
        myComm.Bcast([rbuf[st-1:ed], ed-st+1, MPI.LONG_LONG], 0)
        st = ed + 1
        ed = st + tlim - 1

    RemoteSegStart = np.copy(rbuf[0:RemoteSegs])
    RemoteSegLength = np.copy(rbuf[RemoteSegs:2*RemoteSegs])
    RemoteSegPE = np.copy(rbuf[2*RemoteSegs:3*RemoteSegs])


    # Router init

    res.comp1id = myMap.CompId
    res.comp2id = otherid

    lseg = myMap.Getnlseg(Lid)
    
    my_av_size = 0

    LSegStart = np.empty([lseg], dtype='i8')
    LSegEnd = np.empty([lseg], dtype='i8')
    LSegOffset = np.empty([lseg], dtype='i')

    dt = np.dtype([('val',np.int64),('id',np.int64)])

    permarr = np.empty([lseg], dtype=dt)
    permrank = np.empty([lseg], dtype='i')

    n = 0
    LSegOffset[0] = 0
    for i in range(MySegs):
        if myMap.GSegPE[i] == Lid:
            LSegStart[n] = myMap.GSegStart[i]
            my_av_size = my_av_size + myMap.GSegLength[i]
            LSegEnd[n]= LSegStart[n] + myMap.GSegLength[i] - 1
            if (n > 0):
                odd = LSegEnd[n-1] - LSegStart[n-1] + 1
                LSegOffset[n] = LSegOffset[n-1] + odd
            n = n + 1

    for i in range(lseg):
        permarr[i] = (LSegStart[i],i)
    permarr = np.sort(permarr, order='val')

    for i in range(lseg):
        permrank[i] = permarr[i]['id']

    # Get the number of overlapped processes
    overlap_proc = 0
    max_overlap_segs = 0
    sum_overlap_segs = 0

    rst = 0
    while(1):
        rp = RemoteSegPE[rst]
        for i in range(rst, RemoteSegs):
            if (RemoteSegPE[i] == rp):
                red = i
            else:
                break
        
        rsegs = red - rst + 1
      
        RSegStart = np.empty([rsegs], dtype='i8')
        RSegEnd = np.empty([rsegs], dtype='i8')
        rpermarr = np.empty([rsegs], dtype=dt)

        RSegStart[0:rsegs] = RemoteSegStart[rst:red+1]
        RSegEnd[0:rsegs] = RemoteSegLength[rst:red+1]
        for i in range(rsegs):
            rpermarr[i] = (RSegStart[i], RSegEnd[i])
        rpermarr = np.sort(rpermarr, order='val')
        for i in range(rsegs):
           RSegStart[i] = rpermarr[i]['val']
           RSegEnd[i] = RSegStart[i] + rpermarr[i]['id'] - 1


        # Calculate Overlap
        overlap_seg = 0

        rtag = 0
        for i in range(lseg):
            oseg_in_proc = 0

            x = permrank[i]
            while (RSegEnd[rtag] < LSegStart[x]):
                rtag = rtag + 1
                if (rtag >= rsegs):
                    break
            if (rtag >= rsegs):
                break

            while (1):
                if (RSegStart[rtag] <= LSegEnd[x]):
                    overlap_seg = overlap_seg + 1
                    oseg_in_proc = oseg_in_proc + 1
                    rtag = rtag + 1
                else:
                    break
                if (rtag >= rsegs):
                    break

            if (oseg_in_proc > 0):
                rtag = rtag - 1

        if (overlap_seg > 0):
            overlap_proc = overlap_proc + 1
            if (overlap_seg > max_overlap_segs):
                max_overlap_segs = overlap_seg
            sum_overlap_segs = sum_overlap_segs + overlap_seg

        rst = red + 1
        if (red == RemoteSegs - 1):
            break
    
    # print ("py_router", Lid, overlap_proc, max_overlap_segs)

    count = overlap_proc
    res.nprocs = count
    res.lAvsize = my_av_size

    res.pe_list = np.zeros([count], dtype='i')
    res.num_segs = np.zeros([count], dtype='i')
    res.locsize = np.zeros([count], dtype='i')
    res.seg_offset = np.zeros([count+1], dtype='i')
    res.seg_starts = np.zeros([sum_overlap_segs], dtype='i')
    res.seg_lengths = np.zeros([sum_overlap_segs], dtype='i')

    # res.seg_starts = np.zeros([count, max_overlap_segs], dtype='i')
    # res.seg_lengths = np.zeros([count, max_overlap_segs], dtype='i')


    # allocate(Rout%istatus(MP_STATUS_SIZE,count), &
    # Rout%rstatus(MP_STATUS_SIZE,count), &
    # Rout%rreqs(count),Rout%ireqs(count))

    # ! allocate the number of pointers needed
    # allocate(Rout%ip1(count))

    # ! allocate the number of pointers needed
    # allocate(Rout%rp1(count))


    overlap_proc = 0
    seg_tag = -1

    rst = 0
    while(1):
        rp = RemoteSegPE[rst]
        for i in range(rst, RemoteSegs):
            if (RemoteSegPE[i] == rp):
                red = i
            else:
                break
        
        rsegs = red - rst + 1
      
        RSegStart = np.empty([rsegs], dtype='i8')
        RSegEnd = np.empty([rsegs], dtype='i8')
        rpermarr = np.empty([rsegs], dtype=dt)

        RSegStart[0:rsegs] = RemoteSegStart[rst:red+1]
        RSegEnd[0:rsegs] = RemoteSegLength[rst:red+1]
        for i in range(rsegs):
            rpermarr[i] = (RSegStart[i], RSegEnd[i])
        rpermarr = np.sort(rpermarr, order='val')
        for i in range(rsegs):
           RSegStart[i] = rpermarr[i]['val']
           RSegEnd[i] = RSegStart[i] + rpermarr[i]['id'] - 1


        # Calculate Overlap
        overlap_seg = 0
        SumSegLength = 0
        res.seg_offset[0] = 0

        rtag = 0
        for i in range(lseg):
            oseg_in_proc = 0

            x = permrank[i]
            while (RSegEnd[rtag] < LSegStart[x]):
                rtag = rtag + 1
                if (rtag >= rsegs):
                    break
            if (rtag >= rsegs):
                break

            while (1):
                if (RSegStart[rtag] <= LSegEnd[x]):
                    oseg_in_proc = oseg_in_proc + 1

                    if (RSegStart[rtag] >= LSegStart[x]):
                        ost = RSegStart[rtag]
                    else:
                        ost = LSegStart[x]
                    
                    if (RSegEnd[rtag] <= LSegEnd[x]):
                        oed = RSegEnd[rtag]
                    else:
                        oed = LSegEnd[x]

                    ths_start = LSegOffset[x] + ost - LSegStart[x]
                    ths_ln = oed - ost + 1

                    if (overlap_seg == 0):
                        seg_tag = seg_tag + 1
                        res.seg_starts[seg_tag] = ths_start
                        res.seg_lengths[seg_tag] = ths_ln
                        SumSegLength = SumSegLength + ths_ln
                        overlap_seg = overlap_seg + 1
                    else:
                        if (ths_start == res.seg_starts[seg_tag] + res.seg_lengths[seg_tag]):
                            res.seg_lengths[seg_tag] = res.seg_lengths[seg_tag] + ths_ln
                            SumSegLength = SumSegLength + ths_ln
                        else:
                            seg_tag = seg_tag + 1
                            res.seg_starts[seg_tag] = ths_start
                            res.seg_lengths[seg_tag] = ths_ln
                            SumSegLength = SumSegLength + ths_ln
                            overlap_seg = overlap_seg + 1

                    rtag = rtag + 1
                else:
                    break
                if (rtag >= rsegs):
                    break

            if (oseg_in_proc > 0):
                rtag = rtag - 1

        if (overlap_seg > 0):
            res.num_segs[overlap_proc] = overlap_seg
            res.pe_list[overlap_proc] =  pyMCTWorld.Lid2Gid[rp,otherid-1]
            res.locsize[overlap_proc] = SumSegLength
            overlap_proc = overlap_proc + 1
            res.seg_offset[overlap_proc] = seg_tag + 1

        rst = red + 1
        if (red == RemoteSegs - 1):
            break
    
    del RemoteSegStart
    del RemoteSegLength
    del RemoteSegPE
    del rbuf
    gc.collect()
    #print ("py_router", Lid, res.nprocs)


    return res