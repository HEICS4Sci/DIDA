import mpi4py.MPI as MPI
import numpy as np
from python_mct.realkinds import get_mct_np_dtype

class AttrVect:
    def __init__(self) -> None:
        self.rVal : np.ndarray = np.empty([1])
        self.iVal : np.ndarray = np.empty([1])
        self.numR : int = 0
        self.numI : int = 0
        self.size : int = 0
        self.rList : list[str] = []
        self.iList : list[str] = []
    
    def exportIAttr(self, iName:str) -> np.ndarray:
        res = np.zeros([1], dtype='i')
        if iName in self.iList:
            idx = self.iList.index(iName)
            res = np.copy(self.iVal[:,idx])
        return res

    def importIAttr(self, iName:str, iVal:np.ndarray):
        if iName in self.iList:
            idx = self.iList.index(iName)
            self.iVal[:,idx] = iVal

    def exportRAttr(self, rName:str) -> np.ndarray:
        res = np.zeros([1])
        if rName in self.rList:
            idx = self.rList.index(rName)
            res = np.copy(self.rVal[:,idx])
        return res

    def importRAttr(self, rName:str, rVal:np.ndarray):
        if rName in self.rList:
            idx = self.rList.index(rName)
            self.rVal[:,idx] = rVal

def AttrVectInit(avsize:int, iList:str='', rList:str='') -> AttrVect:
    res = AttrVect()
    
    res.size = avsize

    if rList != '':
        res.rList = rList.split(':')
        res.numR = len(res.rList)
        res.rVal = np.zeros([avsize, res.numR], dtype=get_mct_np_dtype())

    if iList != '':
        res.iList = iList.split(':')
        res.numI = len(res.iList)
        res.iVal = np.zeros([avsize,res.numI],dtype='i')
    
    return res