import mpi4py.MPI as MPI
import numpy as np
from python_mct.PyAttrVect import AttrVect
from python_mct.PyRouter import Router
from python_mct.PyMCTWorld import pyMCTWorld
from python_mct.realkinds import get_mct_mpi_real

DefaultTag = 600

def PyMCTSend(Rout: Router, Av: AttrVect):
    if Rout.nprocs == 0:
        return
    
    numi = Av.numI
    numr = Av.numR

    sendRlst = []
    sendIlst = []
    reqRlst = []
    reqIlst = []

    if numi > 0:
        for i in range(Rout.nprocs):
            sendIlst.append(np.zeros([Rout.locsize[i],numi], dtype='i'))

    if numr > 0:
        for i in range(Rout.nprocs):
            sendRlst.append(np.zeros([Rout.locsize[i], numr], dtype=Av.rVal.dtype))
    
    if numi > 0:
        for i in range(Rout.nprocs):
            tag = 0
            for seg_i in range(Rout.seg_offset[i], Rout.seg_offset[i+1]):
                seg_st = Rout.seg_starts[seg_i]
                seg_lth = Rout.seg_lengths[seg_i]
                sendIlst[i][tag:tag+seg_lth] = Av.iVal[seg_st:seg_st+seg_lth]
                tag = tag + seg_lth


        MyTag = DefaultTag
        for i in range(Rout.nprocs):
            pyMCTWorld.MCTcomm.Send([sendIlst[i], Rout.locsize[i]*numi, MPI.INT], Rout.pe_list[i], tag=MyTag)
            #reqIlst.append(pyMCTWorld.MCTcomm.Isend([sendIlst[i], Rout.locsize[i]*numi, MPI.INT], Rout.pe_list[i], tag=MyTag))
            #req = pyMCTWorld.MCTcomm.Isend([sendIlst[i], Rout.locsize[i]*numi, MPI.INT], Rout.pe_list[i], tag=MyTag)
            #req.Free()
        #MPI.Request.Waitall(reqIlst)

    
    if numr > 0:
        for i in range(Rout.nprocs):
            tag = 0
            for seg_i in range(Rout.seg_offset[i], Rout.seg_offset[i+1]):
                seg_st = Rout.seg_starts[seg_i]
                seg_lth = Rout.seg_lengths[seg_i]
                sendRlst[i][tag:tag+seg_lth] = Av.rVal[seg_st:seg_st+seg_lth]
                tag = tag + seg_lth

        MyTag = DefaultTag + 1
        for i in range(Rout.nprocs):
            pyMCTWorld.MCTcomm.Send([sendRlst[i], Rout.locsize[i]*numr, get_mct_mpi_real()], Rout.pe_list[i], tag=MyTag)
            #reqRlst.append(pyMCTWorld.MCTcomm.Isend([sendRlst[i], Rout.locsize[i]*numr, MPI.DOUBLE], Rout.pe_list[i], tag=MyTag))
            #req = pyMCTWorld.MCTcomm.Isend([sendRlst[i], Rout.locsize[i]*numr, MPI.DOUBLE], Rout.pe_list[i], tag=MyTag)
            #req.Free()

        #MPI.Request.Waitall(reqRlst)



def PyMCTRecv(Rout: Router, Av: AttrVect):
    if Rout.nprocs == 0:
        return
    
    numi = Av.numI
    numr = Av.numR

    recvRlst = []
    recvIlst = []
    reqRlst = []
    reqIlst = []
    statusRlst = []
    statusIlst = []

    if numi > 0:
        for i in range(Rout.nprocs):
            recvIlst.append(np.zeros([Rout.locsize[i],numi], dtype='i'))

    if numr > 0:
        for i in range(Rout.nprocs):
            recvRlst.append(np.zeros([Rout.locsize[i], numr], dtype=Av.rVal.dtype))
    
    if numi > 0:
        MyTag = DefaultTag
        for i in range(Rout.nprocs):
            sts = MPI.Status()
            pyMCTWorld.MCTcomm.Recv([recvIlst[i], Rout.locsize[i]*numi, MPI.INT], Rout.pe_list[i], tag=MyTag, status=sts)
            err = sts.Get_error()
            if err != 0:
                print ('recv_error: error_code: ' + str(err))
            # reqIlst.append(pyMCTWorld.MCTcomm.Irecv([recvIlst[i], Rout.locsize[i]*numi, MPI.INT], Rout.pe_list[i], tag=MyTag))
            # sts = MPI.Status()
            # statusIlst.append(sts)
        # MPI.Request.Waitall(reqIlst, statusIlst)

        for i in range(Rout.nprocs):
            tag = 0
            for seg_i in range(Rout.seg_offset[i], Rout.seg_offset[i+1]):
                seg_st = Rout.seg_starts[seg_i]
                seg_lth = Rout.seg_lengths[seg_i]
                Av.iVal[seg_st:seg_st+seg_lth] = recvIlst[i][tag:tag+seg_lth]
                tag = tag + seg_lth
    
    if numr > 0:
        MyTag = DefaultTag + 1
        for i in range(Rout.nprocs):
            sts = MPI.Status()
            pyMCTWorld.MCTcomm.Recv([recvRlst[i], Rout.locsize[i]*numr, get_mct_mpi_real()], Rout.pe_list[i], tag=MyTag, status=sts)
            err = sts.Get_error()
            if err != 0:
                print ('recv_error: error_code: ' + str(err))
            # reqRlst.append(pyMCTWorld.MCTcomm.Irecv([recvRlst[i], Rout.locsize[i]*numr, MPI.DOUBLE], Rout.pe_list[i], tag=MyTag))
            # sts = MPI.Status()
            # statusRlst.append(sts)
        # MPI.Request.Waitall(reqRlst, statusRlst)

        for i in range(Rout.nprocs):
            tag = 0
            for seg_i in range(Rout.seg_offset[i], Rout.seg_offset[i+1]):
                seg_st = Rout.seg_starts[seg_i]
                seg_lth = Rout.seg_lengths[seg_i]
                Av.rVal[seg_st:seg_st+seg_lth] = recvRlst[i][tag:tag+seg_lth]
                tag = tag + seg_lth