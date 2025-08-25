## Function to set up Sim

from Plant import runPlant, init_pData
from FSW import runFSW, init_fData
from Logging import initLogger,runLogger
import numpy as np

def initSim():
    
    testtime = 4000 #seconds
    dt = 1/10 #seconds
    
    sParams = {
        "testtime": testtime,
        "dt": dt
        }
    
    return sParams

def runSim(pParams,fParams,sParams):
    
    # Initialize
    t = np.float64(0)
    pData = init_pData(pParams)
    fData = init_fData(fParams)
    simData = initLogger(sParams['testtime'],sParams['dt'])
    
    # Run Sim!
    while t <= sParams['testtime']:
            
        pData = runPlant(pParams,sParams,pData,fData,t)
        fData = runFSW(fParams,sParams,fData,pData,t)
        
        simData = runLogger(simData,pData,fData,t)
        
        t = round(t + sParams['dt'],1)
        if not t%1000:
            print(t)
            
    return simData