## Functions for Logging
import numpy as np

def initLogger(testtime,dt):
    
    numPts = int(np.ceil(testtime/dt + 1))
    simData = {}
    
    simData['it'] = 0
    simData['t'] = np.zeros((numPts,))
    simData['Ephem'] = np.zeros((6,numPts))
    simData['Att'] = np.zeros((10,numPts))
    simData['SunECI'] = np.zeros((3,numPts))
    simData['SunBody'] = np.zeros((3,numPts))
    simData['normArrayCurrent'] = np.zeros((numPts,))
    simData['speedRWA'] = np.zeros((3,numPts))
    simData['torqueRWA'] = np.zeros((3,numPts))
    simData['hTotal'] = np.zeros((3,numPts))
    simData['hTotalMag'] = np.zeros((numPts,))
    simData['qRef'] = np.zeros((4,numPts))
    simData['omegaRef'] = np.zeros((3,numPts))
    
    return simData
    
    
def runLogger(simData,pData,fData,t):
    
    simData['t'] = timeLog(simData['t'],t,simData['it'])
    simData['Ephem'] = ephemLog(simData['Ephem'],pData['Ephem'],simData['it'])
    simData['Att'] = attLog(simData['Att'],pData['Att'],simData['it'])
    simData['SunECI'] = vecLog(simData['SunECI'],pData['SunECI'],simData['it'])
    simData['SunBody'] = vecLog(simData['SunBody'],pData['SunBody'],simData['it'])
    simData['normArrayCurrent'] = timeLog(simData['normArrayCurrent'],pData['normArrayCurrent'],simData['it'])
    simData['speedRWA'] = vecLog(simData['speedRWA'],pData['speedRWA'],simData['it'])
    simData['torqueRWA'] = vecLog(simData['torqueRWA'],pData['hRWADot'],simData['it'])
    simData['hTotal'] = vecLog(simData['hTotal'],pData['hTotal'],simData['it'])
    simData['hTotalMag'] = timeLog(simData['hTotalMag'],pData['hTotalMag'],simData['it'])
    simData['qRef'] = quatLog(simData['qRef'],fData['qRef'],simData['it'])
    simData['omegaRef'] = vecLog(simData['omegaRef'],fData['omegaRef'],simData['it'])

    
    
    simData['it'] += 1
    return simData

def timeLog(logger,t,it):
    
    logger[it,] = t
    return logger

def ephemLog(logger,Ephem,it):
    logger[:,it] = Ephem.reshape((6,))
    return logger
    
def attLog(logger,attVec,it):
    logger[:,it] = attVec.reshape((10,))
    return logger

def vecLog(logger,vec,it):
    logger[:,it] = vec.reshape((3,))
    return logger

def quatLog(logger,q,it):
    logger[:,it] = q.reshape((4,))
    return logger