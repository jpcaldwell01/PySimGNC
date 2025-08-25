## Functions for FSW
import numpy as np
import supportFuncs as sF
import math

def initFSW(pParams):
    

    fParams = {
        "maxRWA_torque": pParams['maxRWA_torque'],
        'Mode': 'Idle',
        'RateRef': np.zeros((3,)),
        'NPTptRef': np.array([0,0,1]),
        'SA_Normal': pParams['SA_Normal'],
        'Wheelspace': pParams['Wheelspace'],
        'J': pParams['J']
       }
    return fParams 

def FSW_Commands(fParams,t):
    
    if t == 100:
        fParams['Mode'] = 'Detumble'
        
    elif t == 300:
        fParams['Mode'] = 'Rate'
        fParams['RateRef'] = np.array([1,-0.7,0])*np.pi/180
        
    elif t == 400:
        fParams['Mode'] = 'SunPt'
        
    elif t == 700:
        fParams['Mode'] = 'NPT'
    
    elif t == 850:
        a = 1
        
    
    return fParams

def init_fData(fParams):
    
    fData = {
        'torqueCommandBody': np.zeros((3,)),
        'ptRef': np.array([1,0,0]),
        'omegaRef': np.array([0,0,0]) ,
        'qRef': np.array([0,0,0,1]),
        'torqueCommandRWA': np.zeros((3,)) 
        }
    
    return fData

def runFSW(fParams,sParams,fData,pData,t):
    
    fParams = FSW_Commands(fParams,t)
    fData['ptRef'],fData['qRef'],fData['omegaRef'] = Reference(fParams['Mode'],pData['Ephem'],pData['SunECI'],fParams)
    fData['torqueCommandBody'] = selectController(fParams['Mode'],fData['ptRef'],fData['qRef'],fData['omegaRef'],pData['Att'],pData['SunBody'],fParams['J'])
    fData['torqueCommandRWA'] = wheelCommand(fData['torqueCommandBody'],fParams['Wheelspace'],fParams['maxRWA_torque'])
    
    return fData

def Reference(mode,ephem,sunECI,fParams):
    
    ptRef = np.array([1,0,0])
    qRef = np.array([0,0,0,1])
    omegaRef = np.array([0,0,0])
    
    match mode:
        #case 'Idle':
            #NOTHING!!
        case 'Detumble':
            omegaRef = np.array([0,0,0])
        case 'Rate':
            omegaRef = fParams['RateRef']
        case 'SunPt':
            ptRef = fParams['SA_Normal']
            omegaRef = np.array([0,0,0])
        case 'NPT':
            qRef = NPT(ephem,sunECI,fParams['NPTptRef'],fParams['SA_Normal'])
            
            
    return ptRef, qRef, omegaRef

def selectController(mode,ptRef,qRef,omegaRef,Att,sunBody,J):
    
    match mode:
        case 'Idle':
            torqueCommandBody = np.array([0,0,0])
        case 'Detumble' | 'Rate':
            torqueCommandBody = rateController(omegaRef,Att[4:],J)
        case 'SunPt':
            torqueCommandBody = vecPtController(ptRef,sunBody,Att[4:7],J)
        case 'NPT':
            torqueCommandBody = threeAxisController(qRef,Att[:7],J)

    
    return torqueCommandBody

def wheelCommand(torqueCommandBody,W,maxT):
    
    torqueCommandBody = sF.saturate(torqueCommandBody, -maxT, maxT)
    torqueCommandRWA = W@torqueCommandBody
            
    return torqueCommandRWA

def rateController(wRef,w_alpha,J):
    
    w = w_alpha[:3]
    alpha = w_alpha[3:]
    
    fp = 1
    eta = 1
    wn = 2*np.pi*fp
    kp = wn**2
    kd = 2*eta*wn
    
    alpha = (wRef-w) + kd/kp*(np.zeros(alpha.shape) - alpha)
    torqueCommandBody = J@alpha + np.cross(w,J@w)

    return torqueCommandBody

def vecPtController(ptRef,vecBody,w,J):
    
    fp = 1
    eta = 2
    wn = 2*np.pi*fp
    kp = wn**2
    kd = 2*eta*wn
        
    alpha = np.cross(ptRef,vecBody)*(1-max(0,np.dot(ptRef,vecBody))) + kd/kp*(np.zeros(w.shape) - w)
    torqueCommandBody = J@alpha + np.cross(w,J@w)
    return torqueCommandBody

def threeAxisController(qRef,q_w,J):
    
    qbi = q_w[:4]
    w = q_w[4:]
    
    fp = 0.01
    eta = 1
    wn = 2*np.pi*fp
    kp = wn**2
    kd = 2*eta*wn
    
    dq = sF.qMult(sF.qConj(qRef),qbi)
    dq = dq/np.linalg.norm(dq)
    theta = math.acos(dq[3])*2
    axis = dq[:3]/np.linalg.norm(dq[:3])
    
    alpha = -theta*kp*axis + kd*(np.zeros(w.shape) - w)
    torqueCommandBody = J@alpha + np.cross(w,J@w)
        
    return torqueCommandBody

def NPT(ephem,sunECI,NPTptRef,SA_Normal):
    
    R = ephem[:3]
    NPTvecECI = -R/np.linalg.norm(R)
    constraint = sunECI - NPTvecECI*np.dot(sunECI.reshape((3,)),NPTvecECI)/np.linalg.norm(NPTvecECI)**2
    constraint = constraint/np.linalg.norm(constraint)
    z = np.cross(NPTvecECI.reshape((3,)),constraint.reshape((3,)))
    C = np.concatenate((NPTvecECI,constraint,z.reshape((3,1))),axis=1)
    
    qRef = sF.DCM2Quat(C)
    qRef = qRef/np.linalg.norm(qRef)
    
    return qRef