"""
ModelAcceptance.py
=======

**Author:** Nathan Deg

**Description:**
This module contains the functions that determine whether a fit is reliable enough to be placed into the accepted catalogue
"""


import numpy as np
import pandas as pd
import os.path
from os import path
import multiprocessing as mp

import subprocess

import astropy
from astropy.io import fits
from astropy import units as u
from astropy import wcs
    
def SetCutLimits():
    """
    This function sets the hard limits for the automated acceptance
    """
    #
    lim_nR=5
    #   The inclination limits are for flagging purposes
    lim_Inc=25.
    lim_IncU=75.
    
    lim_VSysErr=15.
    lim_PAErr=15.
    lim_IncErr=15.
    lim_deltaSinI=0.15
    
    #lim_FluxDiff=1.25
    lim_FluxDiff=0.3
    limVRot=0.75
    limSD=0.75
    
    nOutlierMax=0.1

    limSN=0.75

    limDict=locals()
    return limDict
    
def DetermineSuccess(Model,CutLimits,ModelNames,BeamSize_Pix):
    """
    This function determines whether a particular model will be accepted 
    Parameters:
    -------
    Model : Dictionary
        The dictionary containing all the information about the model
    CutLimits : Dictionary
        The dictionary containing the limits for the accept/reject catalogue
    ModelNames : Dictionary
        The dictionary containing various cube names
    BeamSize_Pix : Float
        The size of the beam in pixels
        
    Returns:
    -------
    Model : Dictionary
        The dictionary containing all the information about the model
    """

    #   Build a model check key that can be used to add to the flags file
    ModelCheckDict={}
    CheckKeys=['FitAchieved','nRings','OutlierCheck','Inc_Err','PA_Err','VSys_Err','NaNErrs','FluxCheck','IncLow','IncHigh','MinSize','VRotErrs','SDErrs']
    for key in CheckKeys:
        ModelCheckDict[key]=0

    #   Start by assuming success
    AutoSuccess=1
    #   Set the profile keys to check
    ProfKeys=['POSITIONANGLE_ERR','VSYS_ERR','INCLINATION_ERR']
    LimProfKeys=['lim_PAErr','lim_VSysErr','lim_IncErr']
   
    #  Check whether the model actually was fit
    if Model['ModelFitAchieved']==False:
        AutoSuccess=0
        for key in CheckKeys:
            ModelCheckDict[key]=0
        ModelCheckDict['FitAchieved']=1
    else:
        #   Check the length of the model
        nR=len(Model['Model']['R'])
        if nR <CutLimits['lim_nR']:
            AutoSuccess=0
            ModelCheckDict['nRings']=1
        #   If the limits are equal to the number of rings, we do want to flag it, but not remove it
        if nR == CutLimits['lim_nR']:
            ModelCheckDict['MinSize']=1
        #   The next check is on the number of outliers
        if Model['Model']['nOutliers']/Model['Model']['nBootstraps']> CutLimits['nOutlierMax']:
            AutoSuccess=0
            ModelCheckDict['OutlierCheck']=1
            
        #print(Model['Model'].keys())
        #print(Model['Model']['SN_Integrated'])
        #if np.log10(Model['Model']['SN_Integrated']) <= CutLimits['limSN']:
        #    AutoSuccess=0
            
        #   Check on the PA, Inc, and VSys errors
        i=0
        for key in ProfKeys:
            if Model['Model'][key][0] >= CutLimits[LimProfKeys[i]]:
                AutoSuccess=0
                if key =='VSYS_ERR':
                    ModelCheckDict['VSys_Err']=1
                elif key =='POSITIONANGLE_ERR':
                    ModelCheckDict['PA_Err']=1
                elif key == 'INCLINATION_ERR':
                    ModelCheckDict['Inc_Err']=1
            i+=1
        #   Check on the inclination
        if Model['Model']['INCLINATION'][0] <= CutLimits['lim_Inc']:
            ModelCheckDict['IncLow']=1
            AutoSuccess=0
        elif Model['Model']['INCLINATION'][0] >= CutLimits['lim_IncU']:
            ModelCheckDict['IncHigh']=1
            AutoSuccess=0
        
    #   It is possible for all the bootstraps to fail and have NaN's in the errors.  Reject any model where the geometric errors are NaNs
        SuccessCheck=CheckGeoErrorForNaNs(Model)
        if SuccessCheck==0:
            AutoSuccess=0
            ModelCheckDict['NaNErrs']=1
        #   Check the median velocity errors
        VRatio=Model['Model']['VROT_ERR']/Model['Model']['VROT']
        VRatMet=np.median(VRatio)
        if VRatMet > CutLimits['limVRot']:
           #AutoSuccess=0
           ModelCheckDict['VRotErrs']=1
        #   Also check the median SD errors
        SDRatio=Model['Model']['SURFDENS_ERR']/Model['Model']['SURFDENS']
        SDRatMet=np.median(SDRatio)
        if SDRatMet > CutLimits['limSD']:
           #AutoSuccess=0
           ModelCheckDict['SDErrs']=1
            
        #   Check on the flux
        FluxSuccess=CheckCubeFluxDiff(Model,CutLimits)
        if FluxSuccess==0:
            AutoSuccess=0
            ModelCheckDict['FluxCheck']=1
        
    #   Add the tag to the model
    Model['ModelSuccess']=AutoSuccess
    #   For clarity, go to the flags file and add all the checks to that file --- note that this file will only exist if the fit was achieved
    if Model['ModelFitAchieved']:
        #   First add the flags to the flag file
        AddChecksToFlagFile(Model,ModelNames,ModelCheckDict,CutLimits)
        #   Then set the two key flags that will go into the full output catalogue
    Model=SetAcceptAndModelFlags(Model,ModelCheckDict)
    
    return Model
    
def CheckProjectedVel(Model,ModelNames):
    #print("Check Velocity Limits",ModelNames['CubeFile'])
    #   Open up the velocity cube
    HDU=fits.open(ModelNames['CubeFile'])
    #   Get the Header
    Header=HDU[0].header
    #   Close the cube
    HDU.close()
    #   Get the Min and Max velocities of the cube
    VMin=(Header['NAXIS3']-Header['CRPIX3'])*Header['CDELT3']+Header['CRVAL3']
    VMax=(-Header['CRPIX3'])*Header['CDELT3']+Header['CRVAL3']
    #   Convert to km/s
    VMin=VMin/1000.
    VMax=VMax/1000.
    if VMax < VMin:
        Temp=VMax
        VMax=VMin
        VMin=Temp
    #   Now get the largest rotation velocity
    VModel=np.nanmax(Model['Model']['VROT'])
    #   Get the inclination in radians
    Inc_Radian=Model['Model']['INCLINATION'][0]*np.pi/180.
    #   Get the projected velocity
    VProj=VModel*np.sin(Inc_Radian)
    #   Get the velocity limits using the systemic velocity and projected velocity
    VMLow=Model['Model']['VSYS'][0]-VProj
    VMHigh=Model['Model']['VSYS'][0]+VProj
    #   Do the low and high velocity checks
    AutoSuccess=1
    
    
    if VMLow < VMin:
        AutoSuccess=0
    if VMHigh > VMax:
        AutoSuccess=0
    #print("VCheck",AutoSuccess,VMin,VMax,VMLow,VMHigh)

    return AutoSuccess
    
def CheckGeoErrorForNaNs(Model):
    #   List the various error keys to check
    ErrorKeys=['INCLINATION_ERR','VSYS_ERR','POSITIONANGLE_ERR','XCENTER_ERR','YCENTER_ERR','VDISP_ERR']
    #   Loop through all the keys
    for key in ErrorKeys:
        ErrTest=Model['Model'][key][0]
        if np.isnan(ErrTest):
            Success=0
            return Success

def CheckCubeFluxDiff(Model,CutLimits):

    AutoSuccess=1
    try:
        #   Open the difference cube and get the data
        DCube=fits.open(Model['DiffCube'])
        DData=DCube[0].data
        DCube.close()
        #   Do the same with the model cube
        Cube=fits.open(Model['ProcCube'])
        CData=Cube[0].data
        Cube.close()
        #   And the mask cube
        Mask=fits.open(Model['OriMask'])
        MData=Mask[0].data
        Mask.close()
        #   Now mask the difference and cube data
        DData=DData*MData
        CData=CData*MData
        
        DiffTot=np.abs(np.nansum(DData)/np.nansum(CData))
        #   Normalize the masked difference cube
        #NormDiff=1000.*DData/Model['Model']['RMS']
        #   Get the total flux
        #CTot=np.nansum(CData)
        #   Get the total number of cells
        #nCells=np.nansum(MData)
        #   Get the rms of the normalized difference cube
        #DiffTot=np.sqrt(np.nansum(NormDiff**2.)/(nCells))
    except:
        DiffTot=0.
        CTot=1.
        AutoSuccess=0
    #   If the the normalized difference is above the flux limit, cut it
    if np.abs(DiffTot) >=  CutLimits['lim_FluxDiff']:
        AutoSuccess=0
    return AutoSuccess

def AddChecksToFlagFile(Model,ModelNames,ModelCheckDict,CutLimits):
    #   The flags file should contain all the information about which flags the model passed to be accepted or rejected
    #   The Fotran code writes a text file, but we will want to convert this to a csv
    #   Get the name of the original flag file
    OriFlagFile=ModelNames['FlagFile'].rsplit('.',1)[0]+".txt"
    #   Now read in that file
    with open(OriFlagFile, 'r') as file:
        content = file.readlines()
    #   Store the key lines into a dictionary
    FlagDict={}
    FlagDict['BestFitGoodness']=float(content[1])
    FlagDict['RMS']=float(content[3])
    FlagDict['nCells']=int(content[5])
    FlagDict['NormGoodness']=float(content[7])
    #   Now set the additional flags based on the fits
    TargFlags=['FitFlag','nRingsFlag','PAErrFlag','MedianVErrFlag','VSysErrFlag','NormFluxDiffFlag','IncErrFlag','IncLowFlag','IncHighFlag','MinSizeFlag','NaNErrFlag','OutlierFlag']
    MatchedFlags={'FitFlag':'FitAchieved','nRingsFlag':'nRings','PAErrFlag':'PA_Err','MedianVErrFlag':'VRotErrs','VSysErrFlag':'VSys_Err','NormFluxDiffFlag':'FluxCheck','IncErrFlag':'Inc_Err','IncLowFlag':'IncLow','IncHighFlag':'IncHigh','MinSizeFlag':'MinSize','NaNErrFlag':'NaNErrs','OutlierFlag':'OutlierCheck'}

 
    for key in TargFlags:
        mKey=MatchedFlags[key]
        FlagDict[key]=[ModelCheckDict[mKey]]
        
    DF=pd.DataFrame.from_dict(FlagDict)
    DF.to_csv(ModelNames['FlagFile'],index=False)


def SetAcceptAndModelFlags(Model,ModelCheckDict):
    """
        This function sets a pair of flags for any given model.  The first is the accepted class, while the second is given by a formula that will provide a unique single flag that can be used to recover all specific model flags.
    """
    if Model['ModelFitAchieved']==False:
        Model['Model']['AcceptanceFlag']=0
        Model['Model']['AllFlags']="11111111111111"
        return Model
    
    #   Start by making a flag array
    nFlags=len(ModelCheckDict.keys())
    FlagArr=np.zeros(nFlags,dtype='int')
    fCount=0
    #   Go through each key in order and add them to the array.
    for key in ModelCheckDict.keys():
        FlagArr[fCount]=ModelCheckDict[key]
        fCount+=1
    #   Convert this array into a string and store it in the model.
    Model['Model']['AllFlags']="1"+"".join(map(str, FlagArr))
    
    if Model['ModelSuccess']==1:
        Model['Model']['AcceptanceFlag']=1
    else:
        #   If the model fails, we want to set the acceptance flag to zero except for some special circumstances
        Model['Model']['AcceptanceFlag']=0
        #   It is possible that the only failure is in the inclination flag.  We want to check on that.  We can use our array of flags to do so.
        #   Start by summing all flags up to the inclination flag.  We can do this because we ordered the flags somewhat carefully earlier.
        NonIncFlagSum=np.sum(FlagArr[0:8])
        #   If all these flags equal zero, then only the inclination failed.  In that case, we'll put these into either a second acceptance class
        if NonIncFlagSum==0:
            #   The low inclination flag is in position 8, which goes to acceptance class 2
            if FlagArr[8]==1:
                Model['Model']['AcceptanceFlag']=2
            #   The high inclination flag is in position 9, which goes to acceptance class 3
            elif FlagArr[9]==1:
                Model['Model']['AcceptanceFlag']=3

    return Model
