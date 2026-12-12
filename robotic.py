from astropy.coordinates import SkyCoord,EarthLocation, Angle
from astropy.time import Time, TimeDelta
from astropy.table import Table, hstack, vstack
from astropy.io import fits
import astropy.units as u
from astroplan import Observer, time_grid_from_range
import matplotlib
import matplotlib.pyplot as plt
from pyvista import imred,tv,spectra
from holtztools import html, plots, reminder
import weather

import copy
import glob
import io
import os
import pdb
import numpy as np
import time
import threading
import subprocess
import requests as webrequests
import datetime

import logging
import yaml
import logging.config
 
import focus as dofocus
import reduce
import mail

logger=logging.getLogger(__name__)

import aposong 
import cal
import database

last_thar_time = datetime.datetime.now()

def sind(x) :
    return np.sin(x*np.pi/180.)

class Target() :
    """ Defines a target and how to acquire it
    """
    def __init__(self,name,ra,dec,mag=99.999,epoch=2000.) :
        self.name=name
        self.ra=ra
        self.dec=dec
        self.epoch=epoch
        self.mag=mag

    def table(self) :
        tab =Table()
        tab['targname'] = [self.name]
        tab['ra'] = [self.ra]
        tab['dec'] = [self.dec]
        tab['epoch'] = [self.epoch]
        tab['mag'] = [self.mag]
        return tab

    def acquire(self,display=None) :
        aposong.iodine_out()
        aposong.guide('stop')
        aposong.slew(self.ra,self.dec)

        ret = aposong.guide('start')
        if ret : 
            time.sleep(30)
        else :
            logger.info('guider failed in acquire')
            nightlogger.info('guider failed in acquire')
        return ret

class Schedule() :
    """ Defines an observing schedule
    """
    def __init__(self,name,min_airmass=1.005,max_airmass=1.8,nvisits=1,dt_visit=1.) :
        self.name=name
        self.min_airmass=min_airmass
        self.max_airmass=max_airmass
        self.nvisits=nvisits
        self.dt_visit=dt_visit

    def table(self) :
        tab =Table()
        tab['schedulename' ] = [self.name]
        tab['min_airmass'] = [self.min_airmass]
        tab['max_airmass'] = [self.max_airmass]
        tab['nvisits'] = [self.nvisits]
        tab['dt_visit'] = [self.dt_visit]
        return tab

class Sequence() :
    """ Defines an exposure sequence, and a method of executing it
    """
    def __init__(self,name,filt=['U','B','V','R','I'],n_exp=[1,1,1,1,1],t_exp=[1,1,1,1,1],camera=[0,0,0,0,0],bin=[1,1,1,1,1],thar_exp=[0,0,0,0,0]) :
        self.name=name
        self.n_exp=n_exp
        self.t_exp=t_exp
        self.thar_exp=thar_exp
        self.filt=filt
        self.camera=camera
        self.bin=bin

    def length(self,acquisition=60,filtmove=5,read=15) :
        tot = acquisition
        for filt,nexp,texp in zip(self.filt,self.n_exp,self.t_exp) :
            tot+= filtmove+nexp*(texp+read)
        return tot

    def observe(self,name,display=None,fact=1,nfact=1,header=None,req_no=-1) :
        global last_thar_time
        names = []
        # start back at foc0
        aposong.foc(foc0)
        foc1 = copy.copy(foc0)
        no_exp = 0
        for filt,nexp,texp,cam,bin,thar_exp in zip(self.filt,self.n_exp,self.t_exp,self.camera,self.bin,self.thar_exp) :
            for iexp in range(nexp*nfact) :

                # focus adjustment for altitude
                alt = np.max([np.min([80,aposong.T.Altitude]),30])
                adjustedfoc = int(foc0 + 200*(sind(70)-sind(alt))/(sind(70)-sind(40)))

                # make relative focus adjustment to last position, in case we are using iodine with focus offset
                #aposong.foc(adjustedfoc-foc1,relative=True)

                # add in iodine offset here and do absolute focus move
                if abs(aposong.iodine_pos()-aposong.config['iodinestage_in_pos']) < 0.2 :
                   adjustedfoc += aposong.config['df_iodine']
                aposong.foc(adjustedfoc)

                logger.info('Focus adjustment: alt {:.0f} foc0: {:.0f} adjusted_foc: {:.0f}, foc1: {:.0f}'.format(alt,foc0,adjustedfoc,foc1))
                foc1=copy.copy(adjustedfoc)

                if filt == 'thar' and ((datetime.datetime.now()-last_thar_time).total_seconds() > 300) :
                    logger.info('Expose camera: {:d} exptime: {:.2f} filt: {:s} bin: {:d}, '.format(cam,texp,filt,bin))
                    aposong.guide('pause')
                    time.sleep(10)
                    calnames=cal.cals(thar=nexp,flats=0,thar_exptime=texp,display=display)
                    last_thar_time = datetime.datetime.now()
                    names.extend(calnames)
                    aposong.guide('resume')
                    time.sleep(30)
                else :
                    logger.info('Expose camera: {:d} exptime: {:.2f} filt: {:s} bin: {:d}, '.format(cam,texp*fact,filt,bin))
                    exp=aposong.expose(texp*fact,filt,name=name,display=display,cam=cam,bin=bin,
                                       targ=self.name,header=header,imagetyp='STAR',thar=thar_exp)
                    names.append(exp.name)
                    no_exp+=1
                    load_song_status(req_no,'exec',no_exp=no_exp)
                if (Time.now()-nautical_morn).to(u.hour) > 0*u.hour or not aposong.issafe(): 
                    logger.info('breaking sequence for twilight or not safe')
                    break
        #aposong.iodine_out()
        return names

    def table(self) :
        tab =Table()
        tab['sequencename' ] = [self.name]
        tab['filter'] = [self.filt]
        tab['n_exp'] = [self.n_exp]
        tab['t_exp'] = [self.t_exp]
        tab['thar_exp'] = [self.thar_exp]
        tab['camera'] = [self.camera]
        tab['bin'] = [self.bin]
        return tab

def hamax(dec,airmax,lat) :
    """ Determine maximum hour angle given maximum airmass, declination, and latitude
    """
    hamax=(1/airmax - np.sin(lat)*np.sin(dec) ) / np.cos(lat)*np.cos(dec)
    hamax=np.arccos(hamax)
    return hamax

def secz(ha,dec,lat) :
    """ Determine airmass (secz) given hour angle, declination, and latitude
    """
    secz = (np.sin(lat)*np.sin(dec) + np.cos(lat)*np.cos(dec)*np.cos(ha))**-1
    return secz

def getrequests() :
    """ Get observing parameters for all requests by joining target, sequence, and schedule
    """
    d=database.DBSession()
    tab=d.query(sql='SELECT request_pk,priority, targ.*,sched.*,seq.* FROM robotic.request as req  \
         JOIN robotic.target as targ on req.targname = targ.targname \
         JOIN robotic.schedule as sched on req.schedulename = sched.schedulename \
         JOIN robotic.sequence as seq on req.sequencename = seq.sequencename' ,fmt='table')
    d.close()
    return tab

def getsong(t=None,site='APO',verbose=True,max_airmass=2,dt_focus=10) :
    """ Try to get observing request from SONG database
    """
    apo=EarthLocation.of_site(site)
    if t is None :
        t = Time(Time.now(),location=apo)
    d=database.DBSession(host='song1m_db.apo.nmsu.edu',database='db_song',user='song')
    song_requests=d.query(sql="SELECT * FROM public.obs_request_4 as req JOIN public.obs_request_status_4 as stat ON req.req_no = stat.req_no WHERE stat.status = 'wait'" ,
                         fmt='table')
    d.close()
    if verbose: logger.info('getsong found {:d} targets in wait state'.format(len(song_requests)))
    if len(song_requests) == 0 : return None, None

    song_requests.rename_column('req_prio','priority')
    song_requests.rename_column('right_ascension','ra')
    song_requests.rename_column('declination','dec')
    song_requests.rename_column('object_name','targname')
    priorities = sorted(set(song_requests['priority']),reverse=True)
    for priority in priorities :
      gd=np.where(song_requests['priority'] == priority) 
      for request in song_requests[gd] :
          if verbose: logger.info('Assessing {:s} at priority {:d}'.format(request['targname'],request['priority']))
          ra=Angle(request['ra'], unit=u.hour).to_string(sep=':')
          dec=Angle(request['dec'], unit=u.degree).to_string(sep=':')
          c=SkyCoord("{:s} {:s}".format(ra,dec),unit=(u.hourangle,u.deg))
          ha = t.sidereal_time('mean') - c.ra
          ha.wrap_at(12*u.hourangle,inplace=True)
          am = secz(ha,c.dec,apo.lat)
          while True :
              # if length of sequence will bring us above airmass limit, trim number of exposures
              seq = Sequence(request['targname'],filt=['none'],n_exp=[request['no_exp']],t_exp=[request['exp_time']],camera=3,bin=2)
              length=seq.length()
              haend=ha+(length/3600.)*u.hourangle
              ham=hamax(c.dec,max_airmass,apo.lat).to(u.hourangle)
              dt=ham-haend
              if dt > 0 or request['no_exp'] < 1: break
              request['no_exp'] -= 1
          if request['no_exp'] < 1 : 
              if verbose: logger.info('{:d}, {:s} not enough time for an exposure: {:.2f}, hamax-haend: {:.2f}'.format(request['req_no'],request['targname'],am,dt))
              continue

          if am < 1.0 or am > max_airmass or dt<0 : 
              if verbose: logger.info('{:d}, {:s} out of airmass range {:.2f}, hamax-haend: {:.2f}'.format(request['req_no'],request['targname'],am,dt))
              continue
          if t < Time(request['start_window']) or t > Time(request['stop_window']) :
              if verbose: logger.info('{:d}, {:s} out of window {:s} {:s}'.format(request['req_no'],request['targname'],request['start_window'],request['stop_window']))
              if t > Time(request['stop_window']) :
                  # if we've passed observing window set status to abort  
                  load_song_status(request['req_no'],'abort')
              continue
          else :
              n_exp = request['no_exp'] if request['no_exp']*request['exp_time'] < dt_focus*3600 else int(dt_focus*3600/request['exp_time'])
              if n_exp != request['no_exp'] :
                  logger.info('reducing to n_exp: {:d} from no_exp: {:d} because of dt_focus'.format(n_exp,request['no_exp']))
              if request['obs_mode'] == 'iodine' :
                  request=Table(request)
                  request['filter'] = [['iodine']]
                  request['bin'] = [[2]]
                  request['camera'] = [[3]]
                  request['n_exp'] = [[n_exp]]
                  request['t_exp'] = [[request[0]['exp_time']]]
                  request['thar_exp'] = [[0]]
              elif request['obs_mode'] == 'thar' or request['obs_mode'] == 'none-iodine' :
                  request=Table(request)
                  request['filter'] = [['thar','none','thar']]
                  request['bin'] = [[2,2,2]]
                  request['camera'] = [[3,3,3]]
                  request['n_exp'] = [[request[0]['no_thar_exp'],n_exp,request[0]['no_thar_exp']]]
                  request['t_exp'] = [[120,request[0]['exp_time'],120]]
                  request['thar_exp'] = [[0,0,0]]
              header={}
              header['OBSERVER'] = request['observer'][0]
              header['OBS-MODE'] = request['obs_mode'][0]
              header['PROJECT'] = request['project_name'][0]
              header['PROJ-ID'] = request['project_id'][0]
              header['REQ_NO'] = request['req_no'][0]
              pk=loadrequest(request['targname'][0],'song','song',priority)
              loadtarg(request['targname'][0],request['ra'][0],request['dec'][0],
                       epoch=request['epoch'][0],mag=request['magnitude'][0],clobber=True) 
              request['request_pk'] = [pk]
              return request[0], header
    return None, None

def getlocal(t=None, requests=None, site='APO', criterion='setting',mindec=-90,maxdec=90,skip=None,verbose=True) :
    """ Get best request from local database table of requests and time
    """
    apo=EarthLocation.of_site(site)
    if t is None :
        t = Time(Time.now(),location=apo)
    if requests is None :
        requests = getrequests()

    lst=t.sidereal_time('mean')
    logger.info('Looking for request, lst: {:s}'.format(lst))
    if criterion == 'setting' : 
        tmin=12*u.hourangle
    elif criterion == 'longest' : 
        tmin=0.*u.hourangle
    elif criterion == 'best' : 
        tmin=12.*u.hourangle
    else : 
        logger.error('unknown criterion: ', criterion)
        return
    best=None
    am_best=-1
    dt_best=-1
    d=database.DBSession()
    priorities = sorted(set(requests['priority']),reverse=True)
    for priority in priorities :
      gd=np.where(requests['priority'] == priority) 
      for request in requests[gd] :
        if request['targname'] is None : continue
        if skip is not None and request['targname'] == skip : continue
        c=SkyCoord("{:s} {:s}".format(request['ra'],request['dec']),unit=(u.hourangle,u.deg))
        ha = t.sidereal_time('mean') - c.ra
        ha.wrap_at(12*u.hourangle,inplace=True)
        am = secz(ha,c.dec,apo.lat)

        seq = Sequence(request['targname'],filt=request['filter'],n_exp=request['n_exp'],
                       t_exp=request['t_exp'],camera=request['camera'],bin=request['bin'],thar_exp=request['thar_exp'])
        length=seq.length()
        haend=ha+(length/3600.)*u.hourangle
        ham=hamax(c.dec,request['max_airmass'],apo.lat).to(u.hourangle)
        dt=ham-haend
        hamid=ha+(length/3600./2.)*u.hourangle
        if am < request['min_airmass'] or am > request['max_airmass'] or dt<0 : 
            if verbose: logger.info('{:s} out of airmass range {:.2f}'.format(request['targname'],am))
            continue
        #if c.dec<mindec*u.deg or c.dec>maxdec*u.deg : 
        #    logger.info('{:s} out of declination range'.format(request['targname']))
        #    continue
        obslist=d.query(sql='SELECT * from robotic.observed WHERE request_pk = {:d}'.format(request['request_pk']),fmt='list')
        maxfiles=0
        for o in obslist[1:] :
            maxfiles=np.max([maxfiles,len(o[3])])

        obs=Table(names=('observed_pk','request_pk', 'mjd', 'files'), dtype=('i4','i4','f4','{:d}S24'.format(maxfiles)))
        for o in obslist[1:] :
            while len(o[3]) < maxfiles : o[3].append('')
            try:
                for i,oo in enumerate(o[3]) :
                    if oo == None : o[3][i] = ''
                obs.add_row([o[0],o[1],o[2],o[3]])
            except:
                pdb.set_trace()

        if len(obs)>0:
            if request['nvisits'] > 0 and len(obs) > request['nvisits'] : 
                if verbose: logger.info('{:s} observed enough visits {:d}'.format(request['targname'],len(obs)))
                continue
            dt_visit = t.mjd - np.max(obs['mjd'])
            if dt_visit < request['dt_visit'] :
                if verbose: logger.info('{:s} observed too recently'.format(request['targname']))
                continue

        if (criterion == 'setting' and dt< tmin) :
            best = request
            tmin=ham-haend
            am_best=am
            dt_best=ham-haend
        elif (criterion=='longest' and dt>tmin)  :
            best = request
            tmin=ham-haend
            am_best=am
            dt_best=ham-haend
        elif (criterion == 'best' and abs(hamid)<tmin) :
            best = request
            tmin = abs(hamid)
            am_best=am
            dt_best=abs(hamid)
      # if we found one at this priority, break and continue
      if best is not None : break

    d.close()
    if best is None:
        logger.info('No good request available')
        header = None
    else :
        logger.info('request selected: {:s} {:s}'.format(best['targname'],best['sequencename']))
        header={}
        header['PROJECT'] = 'APO'
        header['REQ_PK'] = best['request_pk']
        header['TARGNAME'] = best['targname']
        header['SCHNAME'] = best['schedulename']
        header['SEQNAME'] = best['sequencename']
    return best, header

def observe_object(request,display=None,acquire=True,fact=1,nfact=1,header=None,req_no=-1) :
    """ Given request, do the observation and record
    """

    logger.info('Observing {:s}, acquire: {}'.format(request['targname'],acquire))
    try :
        # acquire target
        targ = Target(request['targname'],request['ra'],request['dec'],epoch=request['epoch'])
        if acquire : 
            success = targ.acquire(display=display)
            if not success : return False
    except KeyboardInterrupt :
        raise KeyboardInterrupt('CTRL-C')
    except:
        logger.exception('  failed acquire')
        t=Time.now()
        return False

    try :
        # observe requested sequence
        seq = Sequence(request['targname'],filt=request['filter'],bin=request['bin'],
                       n_exp=request['n_exp'],t_exp=request['t_exp'],camera=request['camera'],thar_exp=request['thar_exp'])
        t=Time.now()
        names=seq.observe(targ.name,display=display,fact=fact,nfact=nfact,header=header,req_no=req_no)
        return load_object(request,t.mjd,names)
    except KeyboardInterrupt :
        raise KeyboardInterrupt('CTRL-C')
    except:
        logger.exception('  failed observe')
        return False

def load_song_status(req_no,status,no_exp=None) :
    """ Load status into song obs_request_4_status table
    """
    if req_no < 0 : return
    try :
        tab=Table()
        tab['req_no'] = [req_no]
        tab['ins_at'] = [datetime.datetime.now(datetime.timezone.utc)]
        tab['status'] = [status]
        if no_exp is not None : tab['no_exp'] = [no_exp]
        d=database.DBSession(host='song1m_db.apo.nmsu.edu',database='db_apo',user='song')
        d.update('public.obs_request_status_4',tab)
        d.close()
    except :
        logger.exception('  failed loading song_status')

import psycopg2
def load_status(status) :
    """ Load status into database
    """
    try :
        tab=Table()
        tab['pk'] = [1]
        tab['status'] = [status]
        d=database.DBSession()
        d.update('robotic.status',tab)
        d.close()
    except :
        logger.exception('  failed loading status')

def load_object(request,mjd,names) :
    """ Load observation into database
    """
    # load observation into observed table
    logger.info('Loading observation {:s}'.format(request['targname']))
    try :
        obs=Table()
        obs['request_pk'] = [request['request_pk']]
        obs['mjd'] = [mjd]
        obs['files'] = [names]
        d=database.DBSession()
        d.ingest('robotic.observed',obs,onconflict='update')
        d.close()
    except:
        logger.exception('  failed loading')
        return False

    return True

def observe(focstart=32400,dt_focus=[0.5,1.0,1.0,2.0],display=None,dt_sunset=-2,dt_nautical=-0.3,obs='apo',tz='US/Mountain',
        criterion='best',maxdec=None,cals=[True,True],gtemp=0, stemp=-20, initfoc=True, fact=1, nfact=1, usesong=True) :
  """ Start full observing night sequence 

  Parameters
  ==========
  focstart : integer, default=32400
         initial focus guess
  dt_focus : float, default=[1.5]
         minimum time to wait after focus run before triggering another (will wait for sequence to complete). 
         if list, increment list index each time focus run is done, e.g. to achieve more frequent focus at beginning of night
  display : pyvista TV object
         if specified, display images as they are taken
  dt_sunset : float, default=-2
         time relative to sunset to open dome (only if opening conditions are met)
  dt_nautical : float, default=-0.3
         time relative to nautical twilight to start observations
  obs : str, default='apo'
         observatory name, for getting site coordinates
  tz : str, default='US/Mountain'
         time zone
  criterion : str, default='best'
         criterion for choosing object to observe, 'setting', 'best' or 'longest'
  maxdec : float, default=None
         if given, maximum declination
  cals : bool, default=[True,True]
         if True take cals at begin/end of night
  gtemp : float, default=-5
         set temperature for guide CCD
  stemp : float, default=-15
         set temperature for spectrograph CCD
  initfoc : boot, default=True
         True to take initial focus run, so can set False if restarting after focus has been done
  fact : float, default=1
         factor to increase all database exposure times by
  nfact : int, default=1
         factor to increase all database number of exposures b
  """
  global nautical_morn
  global foc0
  global nightlogger
  global nighterror 

  if not isinstance(dt_focus,list) : dt_focus=[dt_focus]

  # change if you want to try to run across multiple nights!
  night = 0
  while night < 8 :
    # new night
    night+=1

    nightlogger=logging.getLogger('night_logger')
    nightlogger_string = io.StringIO()
    handler = logging.StreamHandler(nightlogger_string)
    formatter = logging.Formatter('%(asctime)s - %(levelname)s - %(message)s')
    handler.setFormatter(logging.Formatter('%(asctime)s - %(levelname)s - %(message)s'))
    nightlogger.addHandler(handler)
    nighterror = ''

    nightlogger.info('Starting night!')
    logger.info('Starting night!')

    ccdok = True
    guideok = True
    domeok = True
    telescopeok = True
    ok = (ccdok, guideok, domeok, telescopeok)

    addr='https://docs.google.com/spreadsheets/d/10XUbViGVJvek49jQ7xD_HOcFLJYxPkCvgL2VAFeCvFE'
    tab=reminder.get(addr,datecol='Start date')
    load_status('closed, waiting for spreadsheet start')
    serror = False
    while serror or tab[tab['dayno'] == datetime.datetime.now().timetuple().tm_yday]['Started'] != 'TRUE' :
        # wait until start box is checked
        logger.info('waiting for spreadsheet start to be set')
        ok = check_connections(*ok,tmax=stemp+2)
        time.sleep(60)
        try : 
            tab=reminder.get(addr,datecol='Start date')
            serror=False
        except :
            print('Error reading spreadsheet')
            serror = True

    logger.info('encl35m: {:s}   encl25m: {:s}'.format(aposong.S.Action('stat35m'),aposong.S.Action('stat25m')))

    site=Observer.at_site(obs,timezone=tz)
    sunset =site.sun_set_time(Time.now(),which='nearest')
    sunrise =site.sun_rise_time(Time.now(),which='next')
    nautical = site.twilight_evening_nautical(Time.now(),which='nearest')
    nautical_morn = site.twilight_morning_nautical(Time.now(),which='next')

    # open MJD file
    f=open('{:d}'.format(int(nautical.mjd)),'w')
    f.close()

    # open dome when safe after desired time relative to sunset
    opentime = sunset+dt_sunset*u.hour
    load_status('closed, waiting for sunset+dt_sunset')
    while (Time.now()-opentime)<0 :
        # wait until sunset + dt_sunset hours 
        logger.info('waiting for sunset+dt_sunset: {:.3f} '.format((opentime-Time.now()).to(u.hour).value,' hours'))
        time.sleep(60)

    # set CCD temperatures
    aposong.settemp(gtemp,cam=0)
    aposong.settemp(stemp,cam=3)

    load_status('closed, waiting for issafe()')
    while not aposong.issafe() and (Time.now()-nautical_morn).to(u.hour) < 0*u.hour : 
        # wait until safe to open based on Safety
        logger.info('waiting for issafe()')
        ok = check_connections(*ok,reenable=True,tmax=stemp+2)
        time.sleep(60)
    logger.info('encl35m: {:s}   encl25m: {:s}'.format(aposong.S.Action('stat35m'),aposong.S.Action('stat25m')))

    # if we haven't opened by morning twilight, we're done for the night!
    if (Time.now()-(nautical_morn+dt_nautical*u.hour)).to(u.hour) > 0*u.hour : 
        logger.info('Never opened before morning twilight')
        nightlogger.info('Never opened before morning twilight')
        if nighterror != '':
            subject='APO SONG observing {:d} completed but with error(s)'.format(int(Time.now().mjd))
            message='Errors: '+nighterror+'\n'+nightlogger_string.getvalue()
        else :
            subject='APO SONG observing {:d} completed successfully'.format(int(Time.now().mjd))
            message=nightlogger_string.getvalue()
        snapshot()
        attachments = ['webcam_snapshot.jpg']
        mail.send(aposong.config['mail_recipients'],subject=subject,
                  message=message.replace('\n','<br>'), html=True)
        # remove MJD file to indicate successful completion
        try :os.remove('{:d}'.format(int(nautical.mjd)))
        except : print('no MJD file to remove?')
        continue

    # open if not already open (e.g., from previous robotic.observe invocation same night)
    if aposong.D.ShutterStatus != 0 :
        aposong.domeopen()
    logger.info('open at: {:s}'.format(Time.now().to_string()))
    nightlogger.info('open at: {:s}'.format(Time.now().to_string()))
    load_status('open, waiting for sunset')

    # wait for sunset to open louvers
    while (Time.now()-sunset).to(u.hour) < 0*u.hour :
        logger.info('waiting for sunset for louvers: {:.3f} '.format((sunset-Time.now()).to(u.hour).value,' hours'))
        # need to sleep longer than dome close time
        time.sleep(120)
        if aposong.D.ShutterStatus != 0 :
            logger.info('closing with domeclose')
            aposong.domeclose()
    if aposong.D.ShutterStatus == 0 : aposong.louvers(True)

    # evening cals
    load_status('evening cals')
    if isinstance(cals,bool) : cals=[cals,cals]
    if cals[0] :
        header={}
        header['OBS-MODE'] = 'cal'
        header['PROJECT'] = 'No-Proj'
        header['PROJ-ID'] = 'No-Proj'
        cal.cals(header=header,flats=1,iodineflats=1,display=display,thar2=90)

    # wait for nautical twilight
    load_status('open, waiting for twilight')
    while (Time.now()-(nautical+dt_nautical*u.hour)).to(u.hour) < 0*u.hour :
        try :
            # if dome has been closed by 3.5m but can now be opened again, do it
            if aposong.issafe() and aposong.D.ShutterStatus != 0 :
                logger.info('reopening dome')
                aposong.domeopen()
                aposong.louvers(True)
            elif aposong.D.ShutterStatus != 0 :
                load_status('closed')
                logger.info('closing with domeclose')
                # call domeclose even if shutter is closed for mirror covers, park, etc.
                aposong.domeclose()
            logger.info('waiting for nautical twilight+dt_nautical: {:.3f}'.format(
                        (nautical+dt_nautical*u.hour-Time.now()).to(u.hour).value,' hours'))
            time.sleep(120)
        except KeyboardInterrupt :
            return

    # full open in case 3.5m has closed while we were waiting or we've only opened dome....
    aposong.domeopen()
    load_status('open')
    aposong.louvers(True)

    # fans off for observing?
    #aposong.fans_off()

    oldtarg=''
    skiptarg=None
    closed = False
    nfocus = 0
    nerror = 0
    doneinitfoc = False if initfoc else True
    foctime=Time.now()
    foc0 = focstart

    # loop for objects until morning nautical twilight
    while (Time.now()-nautical_morn).to(u.hour) < 0*u.hour :

      try :
        tnow=Time.now()
        logger.info('nautical twilight in : {:.3f}'.format((nautical_morn-tnow).to(u.hour).value))

        # close if not safe, open if it has become safe
        if not aposong.issafe() : 
            if not closed :
                logger.info('closing: {:s}'.format(Time.now().to_string()))
                nightlogger.info('closing: {:s}'.format(Time.now().to_string()))
                aposong.domeclose()
                closed = True
            oldtarg=''
            load_status('closed for not safe')
            time.sleep(90)
            continue
        elif aposong.D.ShutterStatus != 0 :
            logger.info('opening: {:s}'.format(Time.now().to_string()))
            nightlogger.info('opening: {:s}'.format(Time.now().to_string()))
            aposong.domeopen()
            load_status('opened after a closure')
            closed = False

        logger.info('tnow-foctime : {:.3f}'.format((tnow-foctime).to(u.hour).value))
        if not doneinitfoc or (tnow-foctime).to(u.hour) > dt_focus[nfocus]*u.hour :
            # focus if it has been more than dt_focus since last focus
            aposong.guide('stop')
            #foc0,best=focus(foc0=foc0,display=display,decs=[90,85,75,65,55,40],iodine=False)
            load_status('focus')
            foc0,best=focus(foc0=foc0,display=display,iodine=False)
            # if successful focus run, increment dt_focus index
            if best > 0 :
                nfocus = nfocus+1 if nfocus+1<len(dt_focus) else len(dt_focus)-1
                foctime=tnow
                doneinitfoc = True
            oldtarg=''
        else :
            # observe best object!
            if usesong : 
                load_status('ready')
                time.sleep(30)
                best,header=getsong(dt_focus=dt_focus[nfocus])
                if best == None :
                    nightlogger.info('No SONG target found')
                else :
                    nightlogger.info('Found SONG target: {:s}, {:d} '.format(best['targname'],best['priority']))
            else : 
                best=None
            best_local,header_local=getlocal(criterion=criterion,maxdec=maxdec,skip=skiptarg)
            if best_local is not None and (best is None or (best_local['priority'] > best['priority'])) :
                best=copy.copy(best_local)
                header=copy.copy(header_local)
                if best is not None :
                    nightlogger.info('observe: LOCAL, {:s}'.format(best['targname']))
                req_no = -1
            elif best is not None :
                req_no = best['req_no']
                nightlogger.info('observe: SONG {:d}, {:s}, {:s}'.format(req_no, best['targname'], best['project_name']))
            if best is None :
                time.sleep(300)
            else :
                nightlogger.info('observe: {:s}'.format(best['targname']))
                logger.info('observe: {:s}'.format(best['targname']))
                load_status('observing {:s}'.format(best['targname']))
                load_song_status(req_no,'exec',no_exp=0)
                success = observe_object(best,display=display,acquire=(best['targname']!=oldtarg),
                                         fact=fact,nfact=nfact,req_no=req_no,header=header)
                nightlogger.info('success: {:d}'.format(success))
                logger.info('success: {:d}'.format(success))
                # if object failed, skip it for the next selection, but can try again after that
                if success : 
                    oldtarg=best['targname'] 
                    skiptarg=None
                    try : 
                        if req_no > 0 :
                            d=database.DBSession(host='song1m_db.apo.nmsu.edu',database='db_song',user='song')
                            best = d.query(sql="SELECT * FROM public.obs_request_4 as req JOIN public.obs_request_status_4 as stat ON req.req_no = stat.req_no WHERE req.req_no = {:d}".format(req_no), fmt='table')
                            d.close()
                            logger.info('no_exp: {:d} no_exp2: {:d}'.format(best[0]['no_exp'],best[0]['no_exp2']))
                            load_song_status(best[0]['req_no'],'done')
                    except KeyError : pass
                else : 
                    skiptarg=best['targname']
                    try: 
                        if req_no > 0 :
                            d=database.DBSession(host='song1m_db.apo.nmsu.edu',database='db_song',user='song')
                            best = d.query(sql="SELECT * FROM public.obs_request_4 as req JOIN public.obs_request_status_4 as stat ON req.req_no = stat.req_no WHERE req.req_no = {:d}".format(req_no), fmt='table')
                            d.close()
                            load_song_status(best[0]['req_no'],'abort')
                    except KeyError : pass
      except KeyboardInterrupt :
          return
 
      except:
          logger.exception('observe error!')
          nerror += 1
          if nerror > 3 : 
              logger.exception('too many errors: turning off usesong')
              nightlogger.exception('too many errors: turning off usesong')
              usesong=False
          time.sleep(300)

      # check if guider, dome, telescope are responding, send text if not
      ok = check_connections(*ok,reenable=True,tmax=stemp+2)

      # if there is an issue, wait to see if condition clears
      while False in ok and (Time.now()-nautical_morn).to(u.hour) < 0*u.hour and aposong.issafe():
          time.sleep(300)
          ok = check_connections(*ok,reenable=True,tmax=stemp+2)

    # close
    try: aposong.guide('stop')
    except: pass
    logger.info('closing for night: {:s}'.format(Time.now().to_string()))
    nightlogger.info('closing for night: {:s}'.format(Time.now().to_string()))
    aposong.domeclose()
    load_status('closed')

    # morning cals
    if cals[1] :
        header={}
        header['OBS-MODE'] = 'cal'
        header['PROJECT'] = 'No-Proj'
        header['PROJ-ID'] = 'No-Proj'
        cal.cals(header=header,flats=1,iodineflats=1,display=display,thar2=90)
        cal.dark(0.,cam=3,n=11,bin=2,name='bias',display=display) 
        cal.dark(300.,cam=3,n=5,bin=2,name='dark_300',display=display) 

    logger.info('completed observing loop!')
    nightlogger.info('completed observing loop!')

    # night log
    try :
        mkhtml()
    except :
        logger.info('FAILED web / auto-reduction')
        nightlogger.info('FAILED web / auto-reduction')
        nighterror +='web/reduction FAILED '

    # send completion email and start sync to NMSU via APOsong/copy
    y,m,d,hr,mi,se = Time.now().ymdhms
    ut = 'UT{:d}{:02d}{:02d}'.format(y-2000,m,d)
    message='<A HREF=https://astronomy.nmsu.edu/1m/data/'+ut+'/'+ut+'.html>'+ut+' astronomy.nmsu.edu web page</A><P>'
    if nighterror != '' :
        subject='APO SONG observing {:d} completed but with error(s)'.format(int(Time.now().mjd))
        message+='Errors: '+nighterror+'\n'+nightlogger_string.getvalue()
    else :
        subject='APO SONG observing {:d} completed successfully'.format(int(Time.now().mjd))
        message+=nightlogger_string.getvalue()

    snapshot()
    attachments = ['webcam_snapshot.jpg','/data/1m/logs/daily.log']
    for attach in ['/data/1m/'+ut+'/focus.png','/data/1m/'+ut+'/throughput.png'] :
        if os.path.exists(attach) :
            attachments.append(attach)
    mail.send(aposong.config['mail_recipients'],subject=subject,
              message=message.replace('\n','<br>'), attachment=attachments,html=True)

    # remove MJD file to indicate successful completion
    try :os.remove('{:d}'.format(int(nautical.mjd)))
    except : print('no MJD file to remove?')

    # start data sync to NMSU after clearing fail since it may take some time
    subprocess.run('copy {:s}'.format(ut),shell=True)
    load_status('robotic stopped')

    # reset cals
    cals=[True,True]

  load_status('robotic stopped')


def focus(foc0=28800,delta=75,n=9,decs=[52],iodine=True,display=None) :
    """ Do focus run for object on meridian
    """    

    for dec in decs :
        t=Time(Time.now(), location=EarthLocation.of_site('APO'))
        lst=t.sidereal_time('mean').value
        niter=0
        ret=focus.getstar(ra=lst,dec=dec)
        #ret=aposong.usno(ra=lst,dec=dec,magmin=8,magmax=10,rad=5*u.degree)
        #while ret< 0 and niter<10 :
        #    ret=aposong.usno(ra=lst,dec=dec,magmin=8,magmax=10) # try with smaller radius, more frequently
        #    niter+=1
        #    time.sleep(10)
        #if ret < 0 : return foc0,-1

        # focus run with iodine cell (if desired)
        if iodine :
            foc0_0=copy.copy(foc0)
            aposong.iodine_in()
            df_iodine=aposong.config['df_iodine'] 
            f,focvals,best=aposong.focrun(foc0+df_iodine,delta,n,exptime=5,filt=None,bin=1,thresh=50,display=display,max=5000)
            alt = aposong.T.Altitude
            logger.info('iodine focus: {:d}  besthf: {:.2f} foc0: {:d}  alt: {:.1f}'.format(f,best,foc0,alt))
            nightlogger.info('iodine focus: {:d}  besthf: {:.2f} foc0: {:d}  alt: {:.1f}'.format(f,best,foc0,alt))
            while f<focvals[2] or f>focvals[-3] :
                # redo if best focus is near end of run
                if (Time.now()-nautical_morn).to(u.hour) > 0*u.hour or not aposong.issafe(): 
                    break
                foc0=copy.copy(f)
                f,focvals,best=aposong.focrun(foc0-delta,delta,n+1,exptime=3,filt=None,bin=1,thresh=100,display=display,max=5000)
                alt = aposong.T.Altitude
                logger.info('iodine focus: {:d}  besthf: {:.2f} foc0: {:d}  alt: {:.1f}'.format(f,best,foc0,alt))
                nightlogger.info('iodine focus: {:d}  besthf: {:.2f} foc0: {:d}  alt: {:.1f}'.format(f,best,foc0,alt))
            aposong.iodine_out()
            foc0=copy.copy(foc0_0)

        # normal focus run
        f,focvals,best=aposong.focrun(foc0,delta,n,exptime=3,filt='open',bin=1,thresh=100,display=display,max=5000)
        alt = aposong.T.Altitude
        logger.info('focus: {:d}  besthf: {:.2f} foc0: {:d}  alt: {:.1f}'.format(f,best,foc0,alt))
        nightlogger.info('focus: {:d}  besthf: {:.2f} foc0: {:d}  alt: {:.1f}'.format(f,best,foc0,alt))
        while f<focvals[2] or f>focvals[-3] :
            # redo if best focus is near end of run
            if (Time.now()-nautical_morn).to(u.hour) > 0*u.hour or not aposong.issafe(): 
                break
            foc0=copy.copy(f)
            f,focvals,best=aposong.focrun(foc0,delta,n,exptime=3,filt=None,bin=1,thresh=100,display=display,max=5000)
            alt = aposong.T.Altitude
            logger.info('focus: {:d}  besthf: {:.2f} foc0: {:d}  alt: {:.1f}'.format(f,best,foc0,alt))
            nightlogger.info('focus: {:d}  besthf: {:.2f} foc0: {:d}  alt: {:.1f}'.format(f,best,foc0,alt))

    return f, best
       
def loadtargs(file,schedule='rv',sequence='UBVRI',insert=False) :
    """ Load database tables from old 1m input file
    """
    fp=open(file,'r')
    lines=fp.readlines()
    requests=[]
    for iline,line in enumerate(lines[2::2]) :
        name,ra,dec,epoch,amin,amax,y,m,d,m,d,umax,utmin,utmax,hmin,hmax,pmax,dmin,nv,dt,foc,df,g,gloc,skip=line.split()
        targ=Target(name,ra,dec)
        targs.append(targ.table())
        c=SkyCoord("{:s} {:s}".format(ra,dec),unit=(u.hourangle,u.deg))
        priority=20
        if iline == 0 :
            rtab = Table( [[name], [schedule],[sequence]], names = ('targname','schedulename','sequencename','priority') )
        else :
            rtab.add_row([name,'rv','UBVRI',priority])
    tab=vstack(targs)
    if insert :
        tab.rename_column('name','targname')
        d=database.DBSession()
        d.ingest('robotic.target',tab,onconflict='update')
        d.ingest('robotic.request',rtab,onconflict='update')
        d.close()

def loadtarg(targname,ra,dec,epoch=2000,mag=99,clobber=False) :
    """ Load a single target into robotic.target

    Parameters
    ==========
    targname : str
               Name of target, must be unique in table
    ra : str
         RA (J2000) in hh:mm:ss
    dec : str
         DEC (J2000) in hh:mm:ss
    mag : float, optional, default=99
         magnitude of target, used to compute throughput in reduction
    """
    out=query('target')
    j=np.where(out['targname'] == targname)[0]
    if len(j) > 0 :
        print('target already exists in database with entry: ')
        out[j].pprint()
        if not clobber :
            resp=input('Do you want to overwrite (y or Y)?')
            if resp not in ['y','Y'] : return

    tab=Table()
    tab['targname'] = [targname]
    tab['ra'] = [ra]
    tab['dec'] = [dec]
    tab['epoch'] = [epoch]
    tab['mag'] = [mag]
    d=database.DBSession()
    d.ingest('robotic.target',tab,onconflict='update')
    d.close()
    print('target table updated')

def loadsched(name,min_airmass=1.0,max_airmass=2,nvisits=1,dt_visit=0) :
    """ Load a single schedule into robotic.schedule

    Parameters
    ==========
    name : str
           name for schedule, must be unique in table
    min_airmass : float, optional, default=1
           minimum airmass
    max_airmass : float, optional, default=2
           maximum airmass
    nvisits : int, optional, default=1
           number of requested visits, set to -1 to keep repeating
    dt_visit : float, optional, default=0
           minimum amount of time between visits in days
    """
    out=query('schedule')
    j=np.where(out['schedulename'] == name)[0]
    if len(j) > 0 :
        print('schedule already exists in database with entry: ')
        out[j].pprint()
        resp=input('Do you want to overwrite (y or Y)?')
        if resp not in ['y','Y'] : return

    d=database.DBSession()
    schedule=Schedule(name,min_airmass=float(min_airmass),max_airmass=float(max_airmass),nvisits=int(nvisits),dt_visit=float(dt_visit))
    d.ingest('robotic.schedule',schedule.table(),onconflict='update')
    d.close()
    print('schedule table updated')

def loadseq(name,t_exp=[1],n_exp=[1],filt=['V'],camera=[0],bin=[1]) :
    """ Load a single sequence into robotic.sequence


    Parameters
    ==========
    name : str
           Unique name for observing sequence
    t_exp : list 
           Exposure times
    n_exp : list of int
           Number of exposures, must have same number of entries as t_exp
    filt : list of str
           Filters ('open' or 'iodine'), must have same number of entries as t_exp
    camera : list of int
           Camera to use (should be 3 for SONG spectrograph), must have same number of entries as t_exp
    bin : list of int
           Binning to use (should be 2 for SONG spectrograph), must have same number of entries as t_exp

    Example
    =======
            loadseq('my_sequence',t_exp=[200,500],n_exp=[1,5],filt=['open','iodine'],camera=[3,3],bin=[3,3])

            would load a sequence called my_sequence that would consist of 1 200s exposure without iodine,
            then 5 500s exposures with iodine.
    """
    out=query('sequence')
    j=np.where(out['sequencename'] == name)[0]
    if len(j) > 0 :
        print('sequence already exists in database with entry: ')
        out[j].pprint()
        resp=input('Do you want to overwrite (y or Y)?')
        if resp not in ['y','Y'] : return

    for var in t_exp, n_exp, filt, camera, bin :
        if len(var) < 5 :
            for i in range(len(var),5) :
                if isinstance(var[0],str) :
                    var.extend([' '])
                else :
                    var.extend([0])
    d=database.DBSession()
    sequence=Sequence(name,filt=filt,t_exp=t_exp,n_exp=n_exp,camera=camera,bin=bin)
    d.ingest('robotic.sequence',sequence.table(),onconflict='update')
    d.close()
    print('sequence table updated')

def loadrequest(targname,seqname,schedname,priority) :
    """ Load a request in local robotic database

    A request consists of a target (with pointing information), a sequence (with
    a specified sequence of exposures), a schedule (saying what is required to
    execute the sequence, and how many times to execute it), and a priority which
    sets the priority relative to other requests that might also meet their
    observability requirements. Targets, sequences, and schedules are loaded into
    their own database tables, and can be used by multiple requests. You can
    see the loaded values using robotic.query()

    Parameters
    ==========
    targname :  str
                Target name, must exist in robotic.target table
    seqname :  str
                Sequence name, must exist in robotic.sequence table
    schedname :  str
                Schedule name, must exist in robotic.schedule table
    priority : int
               Priority, higher number is higher priority
    """
    d=database.DBSession()
    out=query('target')
    if targname not in out['targname'] :
        print('no target {:s} in target table, add it using loadtarg()'.format(targname))
        return
    out=query('sequence')
    if seqname != 'song' and seqname not in out['sequencename'] :
        print('no sequence {:s} in sequence table, add it using loadseq()'.format(seqname))
        return
    out=query('schedule')
    if schedname not in out['schedulename'] :
        print('no schedule {:s} in schedule table, add it using loadsched()'.format(schedname))
        return

    tab=Table()
    tab['targname'] = [targname]
    tab['sequencename'] = [seqname]
    tab['schedulename'] = [schedname]
    tab['priority'] = [priority]
    d.ingest('robotic.request',tab,onconflict='update')
    pk=d.query(sql="select currval('robotic.request_request_pk_seq')")[0][0]
    d.close()
    return pk

def create_request(targname,ra,dec,epoch=2000,filter=['none'],bin=2,n_exp=[1],t_exp=[60],camera=3) :
    """ Creates an observing request for interactive observing with observe_object()
    """
    request={}
    request['targname'] = targname
    request['ra'] = ra
    request['dec'] = dec
    request['epoch'] = epoch
    request['filter'] = filter if isinstance(filter,list) else [filter]
    request['n_exp'] = n_exp if isinstance(n_exp,list) else [n_exp]
    request['t_exp'] = t_exp if isinstance(t_exp,list) else [t_exp]
    request['bin'] = bin if isinstance(bin,list) else [bin]
    request['camera'] = camera if isinstance(camera,list) else [camera]
    return request

def query(table=None) :
    """
    Shows current entries in target, schedule, sequence, or request database table

    Parameters
    ==========
    table : string
            Table to query, must be one of 'target', 'schedule', 'sequence', or 'request'

    Returns
    =======
    astropy Table
            with database entries
    """

    tables=['target','schedule','sequence','request']
    if table not in tables :
        print('table must be one of',tables)
        return
    d=database.DBSession()
    out=d.query('robotic.{:s}'.format(table),fmt='table')
    d.close()
    return out

def mkhtml(mjd=None) :
    """ Make HTML pages for a night of observing

    Parameters
    ----------
    mjd : int, default=None
          make pages for specified MJD, now if mjd=None
    """
    if mjd is None : 
        mjd = int(Time.now().mjd)
    mkmovie(mjd)
    mkfocusplots(mjd,clobber=False)
    mklog(mjd,clobber=False)
    y,m,d,hr,mi,se = Time(mjd,format='mjd').ymdhms
    ut = 'UT{:d}{:02d}{:02d}'.format(y-2000,m,d)
    dofocus.mksum(mjd,hard='/data/1m/'+ut+'/focus.png')
    out=reduce.throughput_all(mjd=mjd,hard='/data/1m/'+ut+'/throughput.png')

def mkmovie(mjd,root='/data/1m/',clobber=False) :
    """ Make guider movies from guide images in guide subdirectory for specified MJD
    """
    y,m,d,hr,mi,se = Time(mjd,format='mjd').ymdhms
    ut = 'UT{:d}{:02d}{:02d}'.format(y-2000,m,d)

    dir=root+ut+'/guide'
    red=imred.Reducer(dir=dir)
    files=sorted(glob.glob(dir+'/acquire*.fits'))
    guides=sorted(glob.glob(dir+'/guide*.fits'))
    ims=[]
    seqs=[]
    for file in files :
        im=int(file.split('.')[-2])
        ims.append(im)
    for i,im in enumerate(ims[1:]) :
        if ims[i+1]-ims[i] > 1 :
            seqs.append([ims[i]+1,ims[i+1]])
    # get last sequence until final guide image
    last=int(sorted(glob.glob(dir+'/guide*.fits'))[-1].split('.')[-2])
    seqs.append([ims[-1],last])

    print(ims)
    print(seqs)
    grid=[]
    row=[]
    for i,seq in enumerate(seqs):
        t=tv.TV()
        out='{:s}/{:d}.mp4'.format(dir,seq[0])
        if clobber or not os.path.isfile(out) :
            #red.movie(range(seq[0],seq[1]),display=t,max=10000,out=out)
            try : red.movie(range(seq[0],seq[1]-1),display=t,max=10000,out=out) # ,text=False)
            except: 
                logger.error('Failure in mkmovie {:d} {:d}'.format(seq[0],seq[1]))
                nightlogger.error('Failure in mkmovie {:d} {:d}'.format(seq[0],seq[1]))
                try: nighterror += ' mkmovie error, '
                except: pass

        if i>0 and i%5 == 0 :
            grid.append(row)
            row=[]
        row.append('guide/{:d}.mp4'.format(seq[0]))
        plt.close(t.fig)
    for ii in range(i%5+1,5) :
        row.append('')
    grid.append(row)
    html.htmltab(grid,file=root+ut+'/guide.html',video=True)

def mkfocusplots(mjd,display=None,root='/data/1m/',clobber=False,hard=True) :
    """ Make focus plot from focus sequences from database for specified MJD
    """
    d=database.DBSession()
    out=d.query('obs.focus',fmt='list')
    d.close()
    i =np.where(np.array(out[0]) == 'mjd')[0][0]
    ifile =np.where(np.array(out[0]) == 'files')[0][0]
    mjds=[]
    files=[]
    for o in out[1:] : 
        mjds.append(o[i])
        files.append(o[ifile])

    gd=np.where(np.array(mjds).astype(int) == mjd)[0]
    sort=np.argsort(np.array(mjds)[gd])

    grid=[]
    row=[]
    i=0
    for seq in gd[sort] :
        print(files[seq])
        try : 
            if clobber or not os.path.isfile(root+files[seq][0].replace('.fits','.png')) :
                dofocus.focus(files[seq],display=display,root=root,plot=True,hard=hard,
                              pixscale=aposong.pixscale(0),thresh=25)
            if i>0 and i%5 == 0 :
                grid.append(row)
                row=[]
            row.append(os.path.basename(files[seq][0].replace('.fits','.png')))
            i+=1
        except : 
            continue
    i-=1
    for ii in range(i%5+1,5) :
        row.append('')
    grid.append(row)
    dir=files[seq][0].split('/')[0]
    html.htmltab(grid,file=root+dir+'/focus.html',size=250)

def mklog(mjd,root='/data/1m/',pause=False,clobber=False,rmsmax=0.0045,display=None,outdir='reduced') :
    """ Makes master log page for specified MJD with observed table, exposure table, and links
    """
    try : print(nighterror)
    except : nighterror = ''

    y,m,d,hr,mi,se = Time(mjd,format='mjd').ymdhms
    ut = 'UT{:d}{:02d}{:02d}'.format(y-2000,m,d)

    d=database.DBSession()
    out=d.query(sql='select * from obs.exposure where mjd>{:d} and mjd<{:d} and camera=3'.format(mjd,mjd+1),fmt='table')
    guideout=d.query(sql='select * from obs.exposure where mjd>{:d} and mjd<{:d} and camera=0'.format(mjd,mjd+1),fmt='table')
    obslist=d.query(sql='''
          select * from robotic.observed as obs 
          join robotic.request as req on obs.request_pk = req.request_pk 
          where mjd>{:d} and mjd<{:d}'''.format(mjd,mjd+1),fmt='list')
    d.close()
    for o in [out,guideout] :
        o['mjd'].format='{:.3f}'
        o['exptime'].format='{:.2f}'
        o['alt'].format='{:.2f}'
        #o['ra'].format='{:.6f}'
        #o['dec'].format='{:.6f}'
        o['ccdtemp'].format='{:.2f}'
    out['airmass'] = 1./np.cos((90-out['alt'])*np.pi/180.)
    out['airmass'].format='{:.2f}'

    maxfiles=50
    #for o in obslist[1:] :
    #    maxfiles=np.max([maxfiles,len(o[3])])

    obs=Table()
    obs=Table(names=('request_pk', 'mjd', 'targname', 'schedulename','sequencename','priority','files'), dtype=('i4','f4', 'S', 'S','S','i4','{:d}S24'.format(maxfiles)))
    for o in obslist[1:] :
        while len(o[3]) < maxfiles : o[3].append('')
        try: obs.add_row([o[1],o[2],o[5],o[6],o[7],o[8],o[3]])
        except: pass

    j = np.argsort(obs['mjd'])
    obs = obs[j]
    obs['request'] = ' '*80
    red=imred.Reducer('SONG')

    # do ThAr first
    wavs=[]
    grid=[]
    row=[]
    i=0
    for f in out['file'] :
            if f.find('thar') >=0 :
                try :
                    imec=reduce.specreduce(root+f,red=red,clobber=clobber,write=True,wav_rmsmax=rmsmax,display=display,outdir=outdir,cr=False)
                    file=imec.header['FILE'].split('.')
                    outfile='{:s}/{:s}_wav.{:s}.fits'.format(os.path.dirname(root+f).replace('1m/','1m/{:s}/'.format(outdir)),file[0],file[-2])
                    try: 
                        if i>0 and i%5 == 0 :
                            grid.append(row)
                            row=[]
                        row.append('../reduced/{:s}/{:s}_wav.{:s}.png'.format(ut,file[0],file[-2]))
                        i+=1
                        wavs.append(spectra.WaveCal(outfile))
                    except: pass
                except :
                    logger.error('Failed ThAr reduce: {:s}'.format(f))
                    try : 
                        nightlogger.error('Failed ThAr reduce: {:s}'.format(f))
                        nighterror += ' ThAr solution error, '
                    except : pass
    i-=1
    for ii in range(i%5+1,5) :
        row.append('')
    grid.append(row)
    html.htmltab(grid,file='{:s}/{:s}/thar.html'.format(root,ut),size=250)

    if len(wavs) < 1 :
        logger.error('No good ThAr frames? rms>rmsmax?')
        try :
            nightlogger.error('No good ThAr frames? rms>rmsmax?')
            nighterror += ' no ThAr solutions, '
        except : pass

    for req,o in enumerate(obs) :
        fig,ax=plots.multi(1,3,figsize=(8,4),hspace=0.001)
        for i,f in enumerate(o['files']) : 
          if f != b'' and f.find( b'thar') <0 :
            try :
                im=red.rd(f.decode())
                imec=reduce.specreduce(f.decode(),red=red,clobber=clobber,write=True,wav=wavs,outdir=outdir)
                if f.find(b'thar')  >= 0 : continue
                t,sn,t_orders,sn_orders=reduce.throughput(imec,ax,os.path.basename(f.decode()),red=red,orders=[34])
                ind=np.where(np.char.find(out['file'],os.path.basename(f.decode()))>=0)[0]
                reduced=Table()
                reduced['request_pk'] = [o['request_pk']]
                reduced['exp_pk'] = [out[ind]['exp_pk'][0]]
                reduced['throughput'] = [t]
                reduced['sn'] = [sn]
                reduced['throughput_orders'] = [t_orders]
                reduced['sn_orders'] = [sn_orders]
                reduced['traceshift'] = [imec.header['T_SHIFT']]
                d=database.DBSession()
                d.ingest('obs.reduced',reduced,onconflict='update')
                d.close()
            except :
                print('error with ',f)
                logger.error('Error reducing {:s}'.format(f))
                try : 
                    nightlogger.error('Error reducing {:s}'.format(f))
                    nighterror += ' reduction error, '
                except : pass
                pass
        for i in range(3) :
            lim = ax[i].get_ylim()
            ax[i].set_ylim(0,lim[1])
        ax[0].legend(fontsize='xx-small')
        fig.savefig('{:s}/{:s}/{:s}_{:d}.png'.format(root,ut,o['targname'].replace(' ','_'),req))
        o['request'] = '<A HREF={:s}_{:d}.png> {:s} </A>'.format(o['targname'].replace(' ','_'),req,o['targname'])
        if pause : pdb.set_trace()
        plt.close()

    for o in [out,guideout] :
        gd = np.where(o['file'] != '')[0]
        o=o[gd]
        j = np.argsort(o['dateobs'])
        o=o[j]
    # not sure why following but seems to be necessary
    j=np.argsort(out['dateobs'])
    out=out[j]

    fp = open('{:s}/{:s}/{:s}.html'.format(root,ut,ut),'w')

    fp.write('<HTML><BODY>\n')
    fp.write('<h2>{:s}  MJD: {:d}</h2><br>'.format(ut,mjd))
    fp.write('<A HREF=guide.html>Guider movies</A><BR>\n')
    fp.write('<A HREF=focus.html>Focus curves</A><BR>\n')
    fp.write('<A HREF=thar.html>ThAr solutions</A><BR>\n')
    fp.write('<A HREF=../reduced/{:s}>Reduced data</A><BR>\n'.format(ut))
    fp.write('<A HREF=focus.png><IMG SRC=focus.png WIDTH=30%></A>\n')
    fp.write('<A HREF=throughput.png><IMG SRC=throughput.png WIDTH=30%></A>\n')
    fp.write('<A HREF=https://irsc.apo.nmsu.edu/graphArchive/{:d}graph.png><IMG SRC=https://irsc.apo.nmsu.edu/graphArchive/{:d}graph.png WIDTH=30%></A>'.format(mjd,mjd))

    fp.write('<p>Observed robotic requests: <BR>\n')
    for o in obs :
        for i,f in enumerate(o['files']) : 
            o['files'][i] = os.path.basename(o['files'][i])
    obs['files'] = obs['files'].astype('<U')
    tab = html.tab(obs['request','mjd','schedulename','sequencename','priority','files'],file=fp)

    fp.write('<p>Spectrograph exposures: <BR>\n')
    tab = html.tab(out['file','dateobs','ra','dec','exptime','airmass','camera','filter','focus','ccdtemp'],file=fp)

    fp.write('<p>Guider exposures: <BR>\n')
    tab = html.tab(guideout['file','dateobs','ra','dec','exptime','camera','filter','focus','ccdtemp'],file=fp)
    fp.write('</BODY></HTML>\n')
    fp.close()

    try : os.symlink('{:s}.html'.format(ut),'{:s}/{:s}/0_{:s}.html'.format(root,ut,ut))
    except: pass

    return out

def check_connections(ccdok,guideok,domeok,telescopeok,reenable=False,tmax=0) :
    global nighterror

    ccdok = aposong.isccdok(ccdok,loggers=[logger,nightlogger],recipients=aposong.config['test_recipients'])
    if not ccdok :
        nighterror += ' CCD connection/temperature error, '
    guideok = aposong.isguideok(guideok,loggers=[logger,nightlogger],recipients=aposong.config['test_recipients'])
    if not guideok :
        nighterror += ' guider connection error, '
    domeok = aposong.isdomeok(domeok,loggers=[logger,nightlogger],recipients=aposong.config['test_recipients'])
    if not domeok :
        nighterror += ' dome connection error, '
    telescopeok = aposong.istelescopeok(telescopeok,loggers=[logger,nightlogger],recipients=aposong.config['test_recipients'])
    if not telescopeok :
        nighterror += ' telescope connection error, '
        if reenable :
            try :
                aposong.pwi.mount_enable(0)
                aposong.pwi.mount_enable(1)
                logger.info('Automatically re-enabling axes')
                nightlogger.info('Automatically re-enabling axes')
                telescopeok = aposong.istelescopeok(telescopeok,loggers=[logger,nightlogger],recipients=aposong.config['test_recipients'])
            except :
                print('Error reenabling axes')
                logger.error('Automatically re-enabling axes')
                nightlogger.error('Automatically re-enabling axes')
                raise Exception('Error reenabling axes')

    return ccdok, guideok, domeok, telescopeok

import cv2
def snapshot(file='webcam_snapshot.jpg',lights=10) :
    """ Get a JPG snapshot from webcam
    """
    auth = webrequests.auth.HTTPDigestAuth('snapshot',os.environ['VIDEOPASS'])
    response=webrequests.get("http://video1m.apo.nmsu.edu/cgi-bin/configManager.cgi?action=setConfig&Lighting[0][0].Mode=Manual&Lighting[0][0].MiddleLight[0].Light={:d}".format(lights),stream=True,auth=auth)
    time.sleep(2)
    response=webrequests.get("http://video1m.apo.nmsu.edu/cgi-bin/snapshot.cgi",stream=True,auth=auth)
    try : os.remove(file)
    except : pass
    fimg=open(file,'wb')
    fimg.write(response.content)
    fimg.close()
    return response.content

