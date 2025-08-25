## Functions for Plotting
import matplotlib.pyplot as plt
import numpy as np
import supportFuncs as sF
import math
from mpl_toolkits.mplot3d import Axes3D


def runPlotter(simData):
    
    plotOrbit(simData['Ephem'])
    plotAtts(simData['t'],simData['Att'],simData['qRef'],simData['omegaRef'])
    plotSunBody(simData['t'],simData['SunBody'],simData['normArrayCurrent'])
    plotDataRWA(simData['t'],simData['speedRWA'],simData['torqueRWA'])
    plotDebug(simData['t'],simData['Att'][:4],simData['qRef'])
    return

def plotOrbit(ephem):
    
    
    ax = plt.figure().add_subplot(projection='3d')

    u = np.linspace(0, 2 * np.pi, 100)
    v = np.linspace(0, np.pi, 100)
    x = 6.378 * np.outer(np.cos(u), np.sin(v))
    y = 6.378 * np.outer(np.sin(u), np.sin(v))
    z = 6.378 * np.outer(np.ones(np.size(u)), np.cos(v))
    ax.plot_surface(x, y, z, color='b')
    ax.plot(ephem[0,:],ephem[1,:],ephem[2,:],'r', lw=1)

    ax.set_xlabel("X Axis")
    ax.set_ylabel("Y Axis")
    ax.set_zlabel("Z Axis")
    ax.set_title("Trajectory")
    
    plt.show()
    return

def plotAtts(t,attVec,qRef,omegaRef):
    
    plt.figure()

    ax1 = plt.subplot(3,1,1)
    ax1.plot(t,np.transpose(attVec[0,:]),'r', lw=1,label='$\epsilon_{1}$')
    ax1.plot(t,np.transpose(attVec[1,:]),'g', lw=1,label='$\epsilon_{2}$')
    ax1.plot(t,np.transpose(attVec[2,:]),'b', lw=1,label='$\epsilon_{3}$')
    ax1.plot(t,np.transpose(attVec[3,:]),'k', lw=1,label='$\eta$')
    
    ax1.plot(t,np.transpose(qRef[0,:]),'r--', lw=1,label='$\epsilon_{1,Ref}$')
    ax1.plot(t,np.transpose(qRef[1,:]),'g--', lw=1,label='$\epsilon_{2,Ref}$')
    ax1.plot(t,np.transpose(qRef[2,:]),'b--', lw=1,label='$\epsilon_{3,Ref}$')
    ax1.plot(t,np.transpose(qRef[3,:]),'k--', lw=1,label='$\eta_{Ref}$')
    #ax1.set_xlabel("Time (s)")
    ax1.set_ylabel("Component Mag")
    ax1.set_title("Body-ECI Quaternion")
    ax1.legend(loc='upper right')
    
    ax2 = plt.subplot(3,1,2)
    ax2.plot(t,np.transpose(attVec[4,:])*180/np.pi,'r', lw=1)
    ax2.plot(t,np.transpose(attVec[5,:])*180/np.pi,'g', lw=1)
    ax2.plot(t,np.transpose(attVec[6,:])*180/np.pi,'b', lw=1)
    
    ax2.plot(t,np.transpose(omegaRef[0,:])*180/np.pi,'r--', lw=1)
    ax2.plot(t,np.transpose(omegaRef[1,:])*180/np.pi,'g--', lw=1)
    ax2.plot(t,np.transpose(omegaRef[2,:])*180/np.pi,'b--', lw=1)
    #ax2.set_xlabel("Time (s)")
    ax2.set_ylabel("Rate (deg/s)")
    ax2.set_title("Body Rates")
    ax2.legend(['X','Y','Z','$X_{Ref}$','$Y_{Ref}$','$Z_{Ref}$'],loc='upper right')
    
    ax3 = plt.subplot(3,1,3)
    ax3.plot(t,np.transpose(attVec[7,:]),'r', lw=1)
    ax3.plot(t,np.transpose(attVec[8,:]),'g', lw=1)
    ax3.plot(t,np.transpose(attVec[9,:]),'b', lw=1)
    ax3.set_xlabel("Time (s)")
    ax3.set_ylabel("Accel (deg/s2)")
    ax3.set_title("Body Accel")
    ax3.legend(['X','Y','Z'],loc='upper right')
    
    ax2.get_shared_x_axes().join(ax1, ax2)
    ax3.get_shared_x_axes().join(ax1, ax3)
    plt.show()

    return


def plotSunBody(t,sunBody,current):
    
    plt.figure()

    ax1 = plt.subplot(2,1,1)
    ax1.plot(t,np.transpose(sunBody[0,:]),'r', lw=1)
    ax1.plot(t,np.transpose(sunBody[1,:]),'g', lw=1)
    ax1.plot(t,np.transpose(sunBody[2,:]),'b', lw=1)
    #ax1.set_xlabel("Time (s)")
    ax1.set_ylabel("Component Magnitude")
    ax1.set_title("Sun Vector in Body")
    ax1.legend(['X','Y','Z'],loc='upper right')
    
    ax2 = plt.subplot(2,1,2)
    ax2.plot(t,current,'k',lw=1)
    ax2.set_xlabel("Time (s)")
    ax2.set_ylabel("Normalized Current")
    ax2.set_title("Normalized Current")    
    ax2.get_shared_x_axes().join(ax1, ax2)

    return
    
def plotDataRWA(t,speedRWA,torqueRWA):
    
    plt.figure()

    ax1 = plt.subplot(2,1,1)
    ax1.plot(t,np.transpose(speedRWA[0,:])*60/2/np.pi,'r', lw=1)
    ax1.plot(t,np.transpose(speedRWA[1,:])*60/2/np.pi,'g', lw=1)
    ax1.plot(t,np.transpose(speedRWA[2,:])*60/2/np.pi,'b', lw=1)
    #ax1.set_xlabel("Time (s)")
    ax1.set_ylabel("Wheel Speed (RPM)")
    ax1.set_title("Wheel Speeds")
    ax1.legend(['X','Y','Z'],loc='upper right')
    
    ax2 = plt.subplot(2,1,2)
    ax2.plot(t,np.transpose(torqueRWA[0,:]),'r', lw=1)
    ax2.plot(t,np.transpose(torqueRWA[1,:]),'g', lw=1)
    ax2.plot(t,np.transpose(torqueRWA[2,:]),'b', lw=1)
    ax2.set_xlabel("Time (s)")
    ax2.set_ylabel("Wheel Torque (Nm)")
    ax2.set_title("Wheel Torques")
    ax2.legend(['X','Y','Z'],loc='upper right')
    
    ax2.get_shared_x_axes().join(ax1, ax2)

    
    return

def plotDebug(t,qbi,qRef):
    
    theta = np.zeros((len(t),))
    for i in range(len(t)):
        dq = sF.qMult(qbi[:,i],sF.qConj(qRef[:,i]))
        dq = dq/np.linalg.norm(dq)
        theta[i] = math.degrees(math.acos(dq[3])*2)
    
    plt.figure()

    ax = plt.subplot(1,1,1)
    ax.plot(t,theta)
    
    return