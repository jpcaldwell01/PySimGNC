## Functions for Plant
import numpy as np
import supportFuncs as sF
from astropy.time import Time

def initPlant():
    
    # Time
    datetime = '2025-04-22T00:00:00'
    
    # State Vector
    rE = 6378 #km
    R0 = np.array([1000+rE,0,0])*1000 #m
    V0 = np.array([0,7.2,0])*1000 #m/s
    
    # Attitude/Rates
    qbi0 = np.array([0,0,0,1]) #np.random.rand(4,1) # Body to ECI quaternion
    qbi0 = qbi0/np.linalg.norm(qbi0)
    wb0 = np.array([1,0.7,-0.5])*np.pi/180 # Body Rates
    
    # Inertia
    mass = 135 #kg
    dims = np.array([1000,1100,510])/1000 #[x,y,z] (m)
    J = np.array([[dims[1]**2 + dims[0]**2, 0, 0],
                  [0, dims[0]**2 + dims[2]**2, 0],
                  [0, 0, dims[2]**2 + dims[1]**2]])*mass/12
    
    # SA Vector
    SA_Normal = np.array([0,1,0])
    
    # RWA Inits
    maxRWA_torque = 0.2 #Nm
    maxRWA_mom = 12 #Nms
    maxRWA_speed = 3600 #RPM
    Wheelspace = np.array([[1,0,0],
                           [0,1,0],
                           [0,0,1]])
    hRWA0 = np.array([0,0,0])
    
    # Clean up inits
    Ephem0 = np.array([R0,V0]).reshape((6,1))
    mJD0 = Time(datetime,format='isot',scale='utc').mjd
    JRWA = maxRWA_mom/(maxRWA_speed*2*np.pi/60)

    # Define pParams dict
    pParams = {
        "Ephem0" : np.float64(Ephem0),
        "qbi0": np.float64(qbi0.reshape((4,1))),
        "wb0": np.float64(wb0),
        "J": np.float64(J),
        "m": np.float64(mass),
        "SA_Normal": np.float64(SA_Normal),
        "mJD0": np.float64(mJD0),
        "maxRWA_torque": np.float64(maxRWA_torque),
        "maxRWA_mom": np.float64(maxRWA_mom),
        "JRWA": np.float64(JRWA),
        "hRWA0": np.float64(hRWA0),
        "Wheelspace": np.float64(Wheelspace)
        
        }
    return pParams

def init_pData(pParams):

    pData = {
        'Ephem': pParams['Ephem0'],
        'Att': np.append(pParams['qbi0'],[pParams['wb0'],np.array([0,0,0])]),
        'J': pParams['J'],
        'm':pParams['m'],
        'mJD': pParams['mJD0'],
        'SunECI': sF.Sun(pParams['mJD0']),
        'SunBody': sF.qTransform(sF.Sun(pParams['mJD0']),pParams['qbi0']),
        'hRWA': pParams['hRWA0'],
        'hRWADot': np.zeros(pParams['hRWA0'].shape),
        'speedRWA': np.zeros(pParams['hRWA0'].shape),
        'hInt': pParams['Wheelspace']@pParams['hRWA0'],
        'hIntDot': np.zeros((3,)),
        'hTotal': pParams['J']@pParams['wb0'] + pParams['hRWA0'],
        'hTotalMag': np.linalg.norm(pParams['J']@pParams['wb0'] + pParams['hRWA0']),
        'normArrayCurrent': getArrayCurrent(sF.qTransform(sF.Sun(pParams['mJD0']),pParams['qbi0']),pParams['SA_Normal'])

        }
    return pData

def runPlant(pParams,sParams,pData,fData,t):
    
    # FSW Commands
    pData['normArrayCurrent'] = getArrayCurrent(pData['SunBody'],pParams['SA_Normal'])
    
    pData['hRWA'],pData['hRWADot'],pData['speedRWA'],pData['hInt'],pData['hIntDot'] = wheelModel(
        fData['torqueCommandRWA'], pData['hRWA'],pParams['Wheelspace'],pParams['JRWA'],
        pParams['maxRWA_torque'],pParams['maxRWA_mom'],sParams['dt'])


    pData['Ephem'] = orbitProp(pData['Ephem'],sParams['dt'])
    pData['Att'],hHub = attProp(pData['Att'],pData['hIntDot'],pData['J'],sParams['dt'])
    pData['SunECI'],pData['SunBody'] = getSun(pData['mJD'],pData['Att'][0:4])

    pData['hTotal'] = hHub + pData['hInt']

    
    pData['mJD'] += sParams['dt']/86400
    return pData
    

def orbitProp(stateVec,dt):
    
    mu = 398600*1000**3
    
    R = stateVec[:3]
    V = stateVec[3:6]

    dV = -mu*R/(np.linalg.norm(R)**3)
    
    Vnew= V + dV*dt
    Rnew = R + V*dt
    
    stateVecNew = np.array([Rnew,Vnew]).reshape((6,1))
    return stateVecNew

def attProp(attVec,Tint,J,dt):
    
    Text = np.zeros((3,))
    
    alpha = np.linalg.solve(J,(Text+Tint)-np.cross(attVec[4:7],J@attVec[4:7]))
    omega = attVec[4:7] + alpha*dt
    qbi = attVec[:4] + dt*sF.quatDeriv(attVec[:4], omega)
    qbi = qbi/np.linalg.norm(qbi)
    
    attVecNew = np.append(qbi,[omega,alpha])
    hHub = J@omega
    return attVecNew, hHub

def getSun(mJD,qbi):
    
    sunECI = sF.Sun(mJD)
    sunBody = sF.qTransform(sunECI,qbi)
    
    return sunECI,sunBody

def wheelModel(torqueCommand,hRWA,W,JRWA,maxT,maxMom,dt):
    
    torqueCommand = np.clip(torqueCommand,-maxT,maxT)
    
    hRWADot = torqueCommand
    
    hRWANew = hRWA + hRWADot*dt
    hRWANew = np.clip(hRWANew,-maxMom,maxMom)
    
    hRWADot = (hRWANew - hRWA)/dt
    
    speedRWA = hRWANew/JRWA
    
    hIntDot = W@hRWADot
    hInt = W@hRWANew + hIntDot*dt


    return hRWANew,hRWADot,speedRWA,hInt,hIntDot

def getArrayCurrent(sunBody,SA_Normal):
    
    normCurrent = sF.saturate(np.dot(sunBody,SA_Normal),0,1)
    return normCurrent
