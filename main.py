## Main Function to Support 6DOF Satellite Sim

"""
Overall Structure:
    - Initialize Sim
        - Plant.initPlant: Define Plant Parameters
        - FSW.initFSW: Define FSW Parameters
        - Sim.initSim: Define Sim Parameters
    - Run Sim:
        - Sim.runSim: code for sim loop
        - Plant.runPlant: Run Plant
        - FSW.runFSW: Run FSW
        - Logger: Logging
    - Plotter: Plotting

"""
from Plant import initPlant
from FSW import initFSW
from Sim import initSim, runSim
from Plotter import runPlotter

#-----------------------------------------
print("Starting Sim!!")
pParams = initPlant()
fParams = initFSW(pParams)
sParams = initSim()

simData = runSim(pParams,fParams,sParams)

runPlotter(simData)


