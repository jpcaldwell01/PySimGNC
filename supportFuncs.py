## Support Functions
import numpy as np
import math

def quatDeriv(q,w):
    
    temp1 = 0.5*w
    cross = np.cross(q[:3],temp1)
    temp3 = q[-1]*temp1 + cross
    temp4 = -1*np.dot(q[:3],temp1)
    
    qDot = np.append(temp3,temp4)
    #wq = np.array([w[0],w[1],w[2],0])
    #qDot = 0.5*qMult(q,wq)
    return qDot

def skew(v):
    S = np.array([[0,-v[2],v[1]],
                 [v[2],0,-v[0]],
                 [-v[1],v[0],0]])
    
    return S

def Sun(mjd):
    # Shamelessly stolen from Mathworks
    # http://mathworks.com/matlabcentral/fileexchange/56042-sun-position?s_tid=FX_rc1_behav
    
    ep  = np.pi/180*(84381.412/3600) # Obliquity of J2000 ecliptic
    T   = (mjd-51544.5)/36525 # Julian cent. since J2000
    
    # Mean anomaly, ecliptic longitude and radius
    M = 2*np.pi * Frac(0.9931267 + 99.9973583*T) #[rad]
    L = 2*np.pi * Frac(0.7859444 + M/np.pi + (6892*np.sin(M) + 72.0*np.sin(2*M))/1296e3) #[rad]
    r = 149.619e9 - 2.499e9*np.cos(M) - 0.021e9*np.cos(2*M) # [m]
    
    # Equatorial position vector
    rSun = R_x(-ep) @ np.reshape([r*np.cos(L), r*np.sin(L), 0],(3,1))
    
    return rSun/np.linalg.norm(rSun)

def Frac(x):
    # Shamelessly stolen from Mathworks
    # http://mathworks.com/matlabcentral/fileexchange/56042-sun-position?s_tid=FX_rc1_behav

    out = x - np.floor(x)
    return out

def R_x(angle):
    # Shamelessly stolen from Mathworks
    # http://mathworks.com/matlabcentral/fileexchange/56042-sun-position?s_tid=FX_rc1_behav
    
    C = np.cos(angle)
    S = np.sin(angle)
    rotmat = np.array([[1,0,0],
                       [0,C,S],
                       [0,-S,C]])
    return rotmat

def qTransform(u,q):
    
    u = u.reshape(3,)
    q = q.reshape(4,)
    
    v = u + 2*np.cross(q[0:3],np.cross(q[0:3],u) - q[3]*u)/np.dot(q,q)
    
    return v

def saturate(val,minval,maxval):
    
    try:
        
        for i in range(len(val)):
            val[i] = max(minval,min(maxval,val[i]))
    except:
        val = max(minval,min(maxval,val))
        
    return val

def qMult(q1,q2):
    
    x0, y0, z0, w0 = q1
    x1, y1, z1, w1 = q2
    q3 = np.array([
        w0*x1 + x0*w1 + y0*z1 - z0*y1,
        w0*y1 - x0*z1 + y0*w1 + z0*x1,
        w0*z1 + x0*y1 - y0*x1 + z0*w1,
        w0*w1 - x0*x1 - y0*y1 - z0*z1])

    return q3

def qConj(q):
    return np.array([-q[0],-q[1],-q[2],q[3]])

def DCM2Quat(D):
    
    q = np.zeros([4,])
    
    T = D[0,0] + D[1,1] + D[2,2]
    M = max( D[0,0], max(D[1,1], max(D[2,2], T )))
    qmax = (1/2) * math.sqrt( 1 - T + 2*M )
    if M == D[0,0]:
            qx = qmax
            qy =  ( D[0,1] + D[1,0] ) / ( 4*qmax )
            qz =  ( D[0,2] + D[2,0] ) / ( 4*qmax )
            qw = ( D[2,1] - D[1,2] ) / ( 4*qmax )
    elif M == D[1,1]:
            qx =  ( D[0,1] + D[1,0] ) / ( 4*qmax )
            qy = qmax
            qz =  ( D[1,2] + D[2,1] ) / ( 4*qmax )
            qw = ( D[0,2] - D[2,0] ) / ( 4*qmax )
    elif M == D[2,2]:
            qx =  ( D[0,2] + D[2,0] ) / ( 4*qmax )
            qy =  ( D[1,2] + D[2,1] ) / ( 4*qmax )
            qz = qmax
            qw = ( D[0,2] - D[2,0] ) / ( 4*qmax )
    else:
            qx = ( D[2,1] - D[1,2] ) / ( 4*qmax )
            qy = ( D[0,2] - D[2,0] ) / ( 4*qmax )
            qz = ( D[1,0] - D[0,1] ) / ( 4*qmax )
            qw = qmax   
    
    q = np.array([qx,qy,qz,qw])

    if qw < 0:
        q *= -1
        
    return q