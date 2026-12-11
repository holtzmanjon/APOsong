from astropy.io import fits
from astropy.time import Time
from astropy.coordinates import SkyCoord
import astropy.units as u
import pdb
import copy
import os

def fixheader(file,iodid=41) :

    with fits.open(file, mode="update") as hdul:

        hdr = hdul[0].header  # Change 0 to the target HDU index if needed

        # if QHY not in header, quit
        if 'QHY' not in hdr['DETECTOR'] :
            print('Not QHY')
            return

        # add IODID
        hdr.set('IODID',iodid,'Iodine cell ID',after='I2POS')
            
        # if we already have TIMESYS = UTC, quit
        if 'TIMESYS' in hdr and 'UTC' in hdr['TIMESYS'] : 
            print('TIMESYS already UTC')
            return
 
        # Add comment to DATE to clarify that is write date 
        hdr.comments['DATE'] = 'File write date: use DATE-OBS for expstart'

        # Add equinox
        hdr.set('EQUINOX',2000.0,'J2000 from telescope',after='DEC')

        # Add TEL-RA/TEL-DEC
        coord = SkyCoord(hdr['RA'], hdr['DEC'], unit=(u.hourangle, u.deg))
        hdr.set('TEL-RA',coord.ra.deg,'Telescope RA (degrees)',after='DEC')
        hdr.set('TEL-DEC',coord.dec.deg,'Telescope DEC (degrees)',after='TEL-RA')

        # if we already have TAI-OBS, use that time, otherwise create it
        #   from DATE-OBS and set time
        if 'TAI-OBS' in hdr :
            t = Time(hdr['TAI-OBS'],scale='tai')
        else :
            t = Time(hdr['DATE-OBS'],scale='tai')

        # Add UTC time in DATE-OBS
        hdr.set('DATE-OBS',t.utc.fits,'UTC time of exposure start')
        hdr.set('TIMESYS','UTC','TAI time converted to UTC',after='DATE-OBS')
        hdr.set('TAI-OBS',t.fits,'TAI time from APO server',after='TIMESYS')

        # If CAMFOCS/SPECFOC is wrong, remove them
        if 'SPECFOC' in hdr and hdr['SPECFOC'] == int(hdr['I_POS']*1000) :
            hdr.remove('SPECFOC')
            hdr.remove('CAMFOCS')

        # if we have ORIGNAME and not APONAME, make APONAME
        if 'ORIGNAME' in hdr and 'APONAME' not in hdr :
            hdr['APONAME'] = hdr['ORIGNAME']
            hdr.remove('ORIGNAME')

        # construct SONGNAME from UTC
        y,m,d,hr,mi,se = t.utc.ymdhms
        songname = 's4_{:04d}-{:02d}-{:02d}T{:02d}-{:02d}-{:02d}.fits'.format(
                y,m,d,hr,mi,int(se))
        hdr['SONGNAME'] = songname
        hdr['ORIGFILE'] = (hdr['SONGNAME'],'For SONG pipeline usage')

        # Create hard link for SONG directory and file name
        try : project = hdr['PROJECT']
        except : project = 'APO'
        if 'QHY' in hdr['DETECTOR']  and project != 'APO' :
            dirname = os.path.dirname(
                '/data/song/star_spec/{:04d}/{:04d}{:02d}{:02d}/night/raw/'.format(y,y,m,d))
            try: os.makedirs(dirname)
            except : pass
            os.link(file,'{:s}/{:s}'.format(dirname,songname))

        # Changes are automatically flushed to disk when exiting the 'with' block

