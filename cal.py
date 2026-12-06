# routines for obtaining calibration data using eShel calibration source
import aposong
import time
from holtztools import plots
from pyvista import imred, spectra, image
from pyvista.dataclass import Data
import matplotlib.pyplot as plt
import pdb
from astropy.table import Table
from scipy import ndimage

def getlamps() :
    state = ['Off','On']
    iswitch =  aposong.getswitch('K8056')
    for dev in range(4):
        print(dev,aposong.SW[iswitch].GetSwitchName(dev),state[aposong.SW[iswitch].GetSwitch(dev)])

def lamps(close=False,mirror=False,thar=False,quartz=False,led=False) :
    """ Send commands to remote socket for eShel calibration control
    """
    iswitch =  aposong.getswitch('K8056')
    for dev,state in enumerate([quartz,thar,led,mirror]) :
        if aposong.SW[iswitch].GetSwitch(dev) != state :
            aposong.SW[iswitch].SetSwitch(dev,state)

def shutter(openshutter=False) :
    """ Command shutter in direct calibration feed
    """
    iswitch =  aposong.getswitch('Noyito')
    if openshutter :
        aposong.SW[iswitch].SetSwitch(0,True)
    else :
        aposong.SW[iswitch].SetSwitch(0,False)
  
def cals(display=None,flats=2,thar=1,flat_exptime=50,iodineflats=0,iodineflat_exptime=60,thar_exptime=120,thar2=0,
         cam=3,bin=2,root='',calstage=True,mirror=False,header=None) :
    """ Take series of eShel cals, flat and ThAr

    Parameters
    ----------
    flats : int, default=2
           number of flats (quartz+led) to take
    thar : int, default=2
           number of ThAr to take
    flat_exptime: float, default=50
           flat (quartz+led) exposure time
    thar_exptime: float, default=120
           ThAr exposure time
    cam : int, default=3
           which camera to use
    bin : int, default=2
           Camera binning
    root  : str, default=''
           root prefix for output file names (prepends 'flat' and 'thar')
    calstage : bool, default=True
           move calstage in before cals, and out afterwards
    mirror : bool, default=False
           move eShel internal calibration mirror, for eShel calibration feed
    display : pyvista tv, default=None
           pyvista display tool to display into if specified
    """

    if calstage :
        foc=aposong.foc()
        aposong.calstage_find(display=display)
        aposong.calstage_in()
    lamps(mirror=mirror,quartz=True,led=True)
    time.sleep(3)
    aposong.gexp(0.01,display=display,name=root+'guide',max=20000)
    names=[]
    if flats>0 :
        for i in range(flats) :
            exp=aposong.expose(flat_exptime,filt=None,bin=bin,display=display,cam=cam,
                               name=root+'flat',imagetyp='FLAT',targ='FLAT',header=header)
            names.append(exp.name)
            # get a 2fiber flat if we're going to get a 2 fiber ThAr
            if thar2>0 :
                shutter(True)
                exp=aposong.expose(flat_exptime,filt=None,bin=bin,display=display,cam=cam,
                                   name=root+'flat2fiber',imagetyp='FLAT',targ='FLAT',header=header)
                names.append(exp.name)
                shutter(False)
    if iodineflats>0 :
        aposong.iodine_in()
        for i in range(iodineflats) :
            exp=aposong.expose(iodineflat_exptime,filt=None,bin=bin,display=display,cam=cam,
                               name=root+'iodineflat',imagetyp='FLATI2',targ='FLATI2',header=header)
            names.append(exp.name)
        aposong.iodine_out()
    if thar>0 :
        lamps(mirror=mirror,thar=True)
        time.sleep(3)
        for i in range(thar) :
            exp=aposong.expose(thar_exptime,filt=None,bin=bin,display=display,cam=cam,
                               name=root+'thar',imagetyp='THAR',targ='THAR',header=header)
            names.append(exp.name)
            # do one with both fibers
            if thar2>0 :
                exp=aposong.expose(thar_exptime,filt=None,bin=bin,display=display,cam=cam,
                                   name=root+'thar2fiber',imagetyp='THAR',targ='THAR',header=header,thar=thar2)
            names.append(exp.name)
    lamps()
    time.sleep(3)
    if calstage :
        aposong.calstage_out()
        aposong.foc(foc)
    return names

def dark(exptime,ccdtemp=None,cam=0,n=5,bin=1,filt=None,name=None,display=None) :
    """ Take one series of darks
    """

    if ccdtemp is not None :
        aposong.settemp(ccdtemp,cam=cam)
        time.sleep(300)
    for i in range(n) :
        if exptime>0 :
            aposong.expose(exptime,cam=cam,light=False,bin=bin,filt=filt,name=name,imagetyp='DARK',targ='DARK',display=display)
        else :
            aposong.expose(exptime,cam=cam,light=False,bin=bin,filt=filt,name=name,imagetyp='BIAS',targ='BIAS',display=display)

def darks(temps=[-10,-5,-15],bins=[2],exps=[30,60,120,180,240,300,600],cam=3,n=11,filt=None,sleep=300) :
    """ Take multiple series of darks at different temps, bins, exptimes
    """
    for temp in temps :
        aposong.settemp(temp,cam=cam)
        time.sleep(sleep)
        for bin in bins :
            for exp in exps :
               name='dark_cam{:d}_temp{:d}_bin{:d}_t{:d}'.format(cam,temp,bin,exp)
               dark(exp,cam=cam,n=n,filt=filt,bin=bin,name=name)


def sfocrun(foc0=427500,red=None,trace=None,wav=None,display=None,plotonly=False) :

    if red == None : red=imred.Reducer('SONG',dir='/data/1m/UT251119')
    if trace == None : trace=spectra.Trace('./UT251119_Trace_fiber2.fits')
    if wav == None : wav=spectra.WaveCal('./UT251119_WaveCal_fiber2.fits')

    if not plotonly :
        aposong.specfoc(foc0)

        aposong.calstage_find()
        aposong.calstage_in()
        lamps(quartz=True,led=True)
        s=aposong.sexp(50,name='flat',display=display,max=65535)
        t=red.reduce(s.name)
        trace.retrace(t)

        lamps(thar=True)

    fiber='specfoc'
    for i,df in enumerate(range(-2500,2501,500)) :
        if not plotonly :
            aposong.specfoc(foc0+df)
            s=aposong.sexp(50,name='{:s}_{:d}'.format(fiber,foc0+df),display=display,max=65535)
            t=red.reduce(s.name)
        else :
            t=red.reduce(267+i)
            if display is not None : 
                display.tv(t)
                display.imexam()
        tec=trace.extract(t)
        wav=spectra.WaveCal('./UT251119_WaveCal_fiber2.fits')
        wav.identify(tec)
        fig,ax=plots.multi(1,2,hspace=0.001)
        plots.plotc(ax[0],wav.waves,wav.fwhm,wav.pix,yr=[0,10],yt='FWHM',colorbar=True,zt='xpixel',cmap='viridis',size=50)
        ax[0].set_ylim(0,10)
        plots.plotc(ax[1],wav.waves,wav.waves/(wav.fwhm*(wav.wave(pixels=[wav.pix,wav.y])-wav.wave(pixels=[wav.pix+1,wav.y]))),wav.pix,
                   colorbar=True,yr=[60000,100000],xt='Wavelength',yt='R',zt='xpixel',size=50,cmap='viridis')
        ax[0].grid()
        ax[1].grid()
        fig.suptitle('specfoc: {:d}'.format(foc0+df))
        fig.savefig('{:s}_{:d}.png'.format(fiber,foc0+df))
        plt.close()
    if not plotonly: 
        lamps()
        aposong.calstage_out()
        aposong.specfoc(foc0)

def focplot(im,thresh=10) :
    """ Make 2D and 1D plots from a ThAr image

        2D plots are for 5 ThAr lines from thar_lines.fits
        1D plots are for extracted ThAr, as measured by wav.identify()

        Parameters
        ==========
        im : str
             ThAr file name
        thresh : float, default=10
             threshold to use for wav.identify()
    """
    tab=Table.read('thar_lines.fits')
    ix=[2,0,1,0,2]
    iy=[2,2,1,0,0]
    red=imred.Reducer('SONG')
    thar=red.reduce(im)
    fig,ax=plots.multi(3,3,hspace=0.001,wspace=0.001)
    try : specfoc=thar.header['SPECFOC']
    except : specfoc=-1
    fig.suptitle('{:s} {:d}'.format(im,specfoc))
    for j,i in enumerate(range(5)) :
        image.gfit2d(thar.data,tab[i]['x'],tab[i]['y'],plot=ax[iy[j],ix[j]],sub=False,size=11)
    trace=spectra.Trace('/data/1m/cal/trace/UT260423_Trace_fiber2.fits')
    wav=spectra.WaveCal('/data/1m/cal/wavecal/UT260423_WaveCal_fiber2.fits')
    tec=trace.extract(thar)
    wav.identify(tec,thresh=thresh)
    fig,ax=plots.multi(1,2,hspace=0.001)
    plots.plotc(ax[0],wav.waves,wav.fwhm,wav.pix,yr=[0,10],yt='FWHM',colorbar=True,zt='xpixel',cmap='viridis',size=50)
    ax[0].set_ylim(0,10)
    plots.plotc(ax[1],wav.waves,wav.waves/(wav.fwhm*(wav.wave(pixels=[wav.pix,wav.y])-wav.wave(pixels=[wav.pix+1,wav.y]))),wav.pix,
               colorbar=True,yr=[60000,100000],xt='Wavelength',yt='R',zt='xpixel',size=50,cmap='viridis')
    ax[0].grid()
    ax[1].grid()
    fig.suptitle('{:s} {:d}'.format(im,specfoc))


def pixflat() :
    red=imred.Reducer('SONG',dir='/home/1m/UT260602')
    red.log().pprint_all()
    flat=red.mkflat(range(11,112))
    flat.write('pixflat_UT260602.fits')
    #smoothed_flat = ndimage.gaussian_filter(flat.data, sigma=25.0)
    #smoothed= image.smooth(flat, [25,25])
    #smoothed= image.smooth(flat, [15,35])
    smoothed= image.smooth(flat, [5,35])
    flat.divide(smoothed).multiply(5*35).write('pixflat_flat_UT260602.fits')
    pixflat=Data.read('pixflat_flat_UT260602.fits')

