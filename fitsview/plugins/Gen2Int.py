#
# Gen2.py -- Gen2 plugin for Ginga FITS viewer
#
# E. Jeschke
#
import sys, os
import re
import time
import traceback
from io import BytesIO
import queue as Queue

from astropy.io import fits as pyfits
import numpy as np

from ginga import GingaPlugin
from ginga import AstroImage, BaseImage
from ginga.util import iohelper
from ginga.misc import Future, Bunch, Task

# g2cam imports
from g2base.remoteObjects import remoteObjects as ro
from g2base.remoteObjects import Monitor
from g2base.astro.frame import Frame
from g2cam.INS import INSdata

# Gen2 imports
import g2client.soundsink as SoundSink


# Regex used to discover/parse frame info
regex_frame = re.compile(r'^mon\.frame\.(\w+)\.Archiver$')


class Gen2Error(Exception):
    pass

class Gen2Int(GingaPlugin.GlobalPlugin):
    """
    NOTE: *** All these methods are running as the GUI thread, unless
    otherwise noted. Do not block!! ***
    """

    def __init__(self, fv):
        # superclass defines some variables for us, like logger
        super().__init__(fv)

        # get plugin settings
        prefs = self.fv.get_preferences()
        self.settings = prefs.create_category('plugin_Gen2Int')
        self.settings.add_defaults(svcname='fitsview', port=13088,
                                   monport=13089, monitor_name='monitor',
                                   subscribe_fits=False, disp_cache=None,
                                   session_name='main')
        self.settings.load()

        self.svcname = self.settings.get('svcname')
        self.port = self.settings.get('port')
        self.monport = self.settings.get('monport')
        self.monitor_name = self.settings.get('monitor_name')
        self.session_name = self.settings.get('session_name')
        # points to a possible display cache of images
        self.disp_cache = self.settings.get('disp_cache')

        self.host = ro.get_myhost(short=True)
        self.ev_quit = self.fv.ev_quit
        self.queue = Queue.Queue()

        # monitor channels we are interested in
        self.channels = ['fits', 'sessions']
        self.insnames = []
        self.inscodes = []
        self.propid = None

        ro.init([self.host])

        # for looking up instrument names
        self.insconfig = INSdata()
        self.pfs_arm_dct = {'1': 'B', '2': 'R', '3': 'N', '4': 'R'}


        # make a name for our monitor
        mymonname = '{}-{}-{}.mon'.format(self.svcname,
                                          self.host,
                                          self.monport)

        threadPool = self.fv.get_threadPool()

        # Create a local pub sub instance
        self.monitor = Monitor.Monitor(mymonname, self.logger,
                                       threadPool=threadPool,
                                       ev_quit=self.ev_quit)

        self.sndsink = SoundSink.SoundSource(monitor=self.monitor,
                                             logger=self.logger,
                                             channels=['sound'])

        self.status_srv = ro.remoteObjectProxy('status')
        self.sessions_svc = ro.remoteObjectProxy('sessions')

        # some of the other plugins expect this handle to be available
        # via fv
        self.fv.controller = self

    def start(self):
        self.logger.info("Gen2 plugin starting up...")
        threadPool = self.fv.get_threadPool()
        task = Task.FuncTask2(self.load_images_loop)
        threadPool.addTask(task)

        # Startup monitor threadpool
        self.monitor.start(wait=True)

        # Configure logger for logging via our monitor
        ## mymon.logmon(logger, 'monlog', ['logs'])

        # start_server is necessary if we are subscribing, but not if only
        # publishing
        self.logger.info("starting monitor on port {}".format(self.monport))
        self.monitor.start_server(wait=True, port=self.monport)

        # subscribe our monitor to the central monitor hub
        self.monitor.subscribe_remote(self.monitor_name, self.channels, {})
        # publishing for remote command executions
        self.monitor.publish_to('monitor', ['sound', 'g2task'], {})

        if self.settings.get('subscribe_fits', False):
            # Register local fits info subscription callback
            self.monitor.subscribe_cb(self.arr_fitsinfo, ['fits'])
        self.monitor.subscribe_cb(self.arr_sessinfo, ['sessions'])
        #self.monitor.subscribe_cb(self.arr_taskinfo, ['taskmgr'])

        # find out what instruments are allocated in our session
        info = self.sessions_svc.getSessionInfo(self.session_name)
        self._update_session(info)

        # Create our remote service object

        threadPool = self.fv.get_threadPool()
        # methods that can be called from outside via our service
        method_list = ['callGlobalPlugin', 'callGlobalPlugin2',
                       'display_fitsbuf2', 'display_fitsbuf3']
        # Called by clients of both ages, so it answers both ways;
        # ro.compat_transports puts XML-RPC first, which is what keeps it
        # the primary an un-upgraded caller reads.  The monitor above needs
        # no such thing -- it is ours, and only the new stack subscribes
        # to it.
        self.viewsvc = ro.remoteObjectServer(svcname=self.svcname,
                                             obj=self,
                                             logger=self.logger,
                                             ev_quit=self.ev_quit,
                                             port=self.port,
                                             usethread=True,
                                             transport=ro.compat_transports,
                                             threadPool=threadPool,
                                             method_list=method_list)

        self.logger.info("starting fits viewing service on port {}".format(self.port))
        self.viewsvc.ro_start()
        self.logger.info("Gen2 plugin startup completed.")

    def stop(self):
        self.logger.info("Gen2 plugin shutting down...")
        self.ev_quit.set()
        self.viewsvc.ro_stop(wait=True)
        self.monitor.stop_server(wait=True)
        self.monitor.stop(wait=True)
        self.logger.info("Gen2 plugin stopped.")


    #############################################################
    #    Here come the Gen2 commands
    #############################################################

    def fetch(self, stat_d):
        self.logger.info("calling status fetch")
        res_d = self.status_srv.fetch(stat_d)
        self.logger.info("status fetch returned with %s" % str(res_d))
        stat_d.update(res_d)

    def store(self, stat_d):
        self.logger.info("calling status store")
        self.status_srv.store(stat_d)

    def load_image(self, filepath, idx=None):
        image = self.fv.load_image(filepath, idx=idx)

        # override the name, suppressing "[0]" at the end
        # because this messes up Gen2 operations, which index
        # the image by frameid
        name = image.get('name', None)
        if name is None:
            (dir, filename) = os.path.split(filepath)
            (name, ext) = os.path.splitext(filename)

        match = re.match(r'^(.+)\[0\]$', name)
        if match:
            name = match.group(1)

        image.set(name=name)
        return image

    def load_file(self, filepath, chname=None, wait=True,
                  image_loader=None):
        """Loads a command file from _filepath_ into the commands window.
        """
        try:
            info = iohelper.get_fileinfo(filepath)
            # <-- filepath should now be a real file in the filesystem
            self.logger.debug("fileinfo=%s" % (str(info)))

            image = self.open_fits(info.filepath, channel=chname,
                                   wait=wait,
                                   image_loader=image_loader)
            return image

        except Exception as e:
            errmsg = "Unable to open '%s': %s" % (
                filepath, str(e))
            self.fv.show_error(errmsg)
            return ro.ERROR

    def get_chname(self, frameid, header, chname):
        """Determine the channel name from the FRAMEID, FITS header and
        default CHNAME.
        """
        fr = Frame(frameid)
        if fr.inscode == 'PFS':
            if fr.frametype in ('A', 'B'):
                digits = str(fr.number)
                # PFS data model: spectrograph indicated by second digit from right,
                # arm indicated by right-most digit
                spg, arm = digits[-2], self.pfs_arm_dct[digits[-1]]
                chname = f"PFS{fr.frametype}_{arm}{spg}"
            else:
                chname = fr.inscode + fr.frametype

        elif fr.inscode in ['MCS', 'FCS', 'SUK']:
            det_id = int(header['DET-ID'])
            chname = chname + f'_{det_id}'

        return chname

    def get_wsname(self, chname):
        """Determine the workspace from the CHNAME.
        """
        wsname = 'channels'     # the default
        if chname.startswith('PFS'):
            if chname[3] in ('A', 'B'):
                # spectrograph indicated by last character of channel name
                spg = chname[-1]
                wsname = f"PFS_{spg}"

        elif chname.startswith('FOCAS'):
            wsname = 'FOCAS'
        elif chname.startswith('MOIRCS'):
            wsname = 'MOIRCS'

        return wsname

    def load_frame(self, frameid):
        """Load a frame by name, for something that has only the name.

        Where a frame lives is Gen2's business rather than the caller's, so
        it is worked out here: the ObsLog plugin used to build this path
        itself, which meant a log table had to know the summit's directory
        layout, and the analysis hosts -- where the same table runs over a
        different one -- had to carry their own copy of it to say so.

        :return: the channel the frame was loaded into.
        """
        insname = self.insconfig.getNameByFrameId(frameid)
        filepath = os.path.join('/gen2', 'share', 'data', insname,
                                frameid + '.fits')
        self.logger.info("loading '%s'" % (filepath,))
        bnch = self.open_fits(filepath, frameid=frameid,
                              display_image=True, wait=True)
        return bnch.chname

    def open_fits(self, filepath, frameid=None, channel=None, wait=False,
                  image_loader=None, display_image=True):

        dirname, filename = os.path.split(filepath)

        if image_loader is None:
            image_loader = self.load_image

        try:
            info = iohelper.get_fileinfo(filepath)
            filepath = info.filepath

            kwdargs = {}
            idx = None
            if info.numhdu is not None:
                idx = max(0, info.numhdu)
                kwdargs['idx'] = idx

            image = image_loader(filepath, **kwdargs)

            assert isinstance(image, BaseImage.ViewerObjectBase), \
                   ValueError("Loader did not produce a loadable item: %s" % (
                str(type(image))))

        except Exception as e:
            errmsg = "Failed to load file '%s': %s" % (
                filepath, str(e))
            self.logger.error(errmsg)
            try:
                (etyp, value, tb) = sys.exc_info()
                tb_str = "\n".join(traceback.format_tb(tb))
            except Exception as e:
                tb_str = "Traceback information unavailable."

            self.fv.gui_do(self.fv.show_error, errmsg + '\n' + tb_str)
            return None

        future = Future.Future()
        future.freeze(image_loader, filepath, **kwdargs)

        # Save a future for this image to reload it later if we
        # have to remove it from memory
        image.set(loader=image_loader, image_future=future)

        if image.get('path', None) is None:
            image.set(path=filepath)

        header = image.get_header()
        propid = header.get('PROP-ID', 'xxxxx').strip()

        try:
            if frameid:
                name = frameid
            else:
                (name, ext) = os.path.splitext(filename)
                #frameid = header.get('FRAMEID', 'N/A').strip()
                fr = Frame(filename)
                frameid = fr.frameid

            chname = self.insconfig.getNameByFrameId(frameid)

        except Exception as e:
            self.logger.warn("Error getting FRAMEID from fits header of %s: %s" % (
                filename, str(e)))
            chname = 'Image'

        if not channel:
            channel = self.get_chname(frameid, header, chname)

        image.set(name=name, chname=channel)

        wsname = self.get_wsname(channel)
        bnch = Bunch.Bunch(filepath=filepath,
                           frameid=frameid, propid=propid,
                           chname=channel, wsname=wsname,
                           imname=name, image=image)

        # Display image.  If the wait parameter is False then don't wait
        # for the image to load into the viewer
        if display_image:
            if not wait:
                self.queue.put(bnch)
            else:
                self.fv.gui_call(self.fv.add_image, name, image,
                                 chname=channel, wsname=wsname)

        return bnch

    def _check_frameid(self, frameid):
        # check if this frame is from an instrument allocated to our session;
        # if not, don't display it
        fr = Frame(frameid)
        if fr.inscode not in self.inscodes:
            insname = self.insconfig.getNameByCode(fr.inscode)
            self.logger.info("frame {} for instrument '{}', not in allocated instruments: {}--skipping".format(frameid, insname, self.insnames))
            return False

        return True

    def _check_propid(self, propid):
        # check if this frame is from a PROP-ID allocated to our session;
        # if not, don't display it
        if propid != self.propid:
            self.logger.info("PROP-ID '{}' doesn't match session PROP-ID: {}--skipping".format(propid, self.propid))
            return False

        return True

    def load_images_loop(self):
        self.logger.info("load images loop starting up...")
        self.fv.assert_nongui_thread()

        filepath = None
        while not self.ev_quit.is_set():
            try:
                bnch = self.queue.get(block=True, timeout=0.1)
                filepath = bnch.get('filepath', None)
                assert filepath is not None
                insname = bnch.insname

                if 'frameid' in bnch and not self._check_frameid(bnch.frameid):
                    # we know the frameid beforehand and can check it against
                    # the current instrument allocations
                    continue

                if bnch.get('image', None) is None:
                    # need to open the file and create the image here
                    filepath = bnch.get('filepath', None)
                    assert filepath is not None

                    bnch = self.open_fits(filepath, display_image=False)

                    if 'frameid' in bnch and not self._check_frameid(bnch.frameid):
                        # we didn't know the frameid before opening the file;
                        # check against the current instrument allocations
                        continue

                    # NOTE: disable check for certain instruments that don't
                    # include PROP-ID in prihdr
                    # NOTE: we are not getting the primary header for PFS
                    if insname not in ['AO188', 'PFS']:
                        if 'propid' in bnch and not self._check_propid(bnch.propid):
                            # we didn't know the propid before opening the file;
                            # check against the current session propid allocation
                            continue

                # <-- ok to display this file and image is opened
                wsname = bnch.wsname

                # create this channel if it does not exist
                chname = bnch.chname
                if not self.fv.has_channel(chname):
                    # create the channel in this workspace
                    prefs = self.fv.get_preferences()
                    settings = prefs.create_category(f'channel_{chname}')
                    settings.set(numImages=1, raisenew=False,
                                 focus_indicator=False)
                    self.fv.gui_call(self.fv.add_channel, chname,
                                     settings=settings, workspace=wsname)

                # add our image to the channel
                self.fv.gui_do(self.fv.add_image, bnch.imname, bnch.image,
                               chname=chname)

            except Queue.Empty:
                continue

            except Exception as e:
                self.logger.error(f"Error displaying image '{filepath}': {e}",
                                  exc_info=True)

        self.logger.info("load images loop terminating...")


    #############################################################
    # methods that are called from Gen2 observation control
    #############################################################

    def display_fitsbuf2(self, imname, chname, img_buf, shape, dtype,
                         header, metadata):
        """Display a FITS image buffer.  Parameters:
        _imname_: name of the image
        _chname_: name of the channel to display the image
        _img_buf_: ascii encoded numpy containing image data
        _shape_: numpy image shape as a tuple
        _dtype_: numpy data type as a str
        _header_: fits file header as a dictionary
        _metadata_: metadata about image to attach to image
        """

        self.logger.info("received image data: name=%s len=%d shape=%s dtype=%s" % (
            imname, len(img_buf), str(shape), dtype))

        # Decode binary data
        img_buf = ro.binary_decode(img_buf)

        if dtype == '':
            dtype = np.float32
        else:
            # string to actual type
            #dtype = getattr(numpy, dtype)
            pass

        try:
            if metadata.get('compressed', False):
                img_buf = ro.uncompress(img_buf)

            byteswap = metadata.get('byteswap', False)

            # Create image container
            image = AstroImage.AstroImage(logger=self.logger)
            image.load_buffer(img_buf, shape, dtype, byteswap=byteswap,
                              metadata=metadata)

            image.set(name=imname)
            image.update_keywords(header)

        except Exception as e:
            # Some kind of error decoding the value
            self.logger.error("Error creating image data for '%s': %s" % (
                imname, str(e)))
            return ro.ERROR

        # Enqueue image to display datasrc
        self.fv.gui_do(self.fv.add_image, imname, image, chname=chname)

        return ro.OK

    def display_fitsbuf3(self, imname, chname, img_buf, num_hdu,
                         metadata):
        # Decode binary data
        img_buf = ro.binary_decode(img_buf)
        self.logger.info("received image data '%s': len=%d" % (
            imname, len(img_buf)))

        if metadata.get('compressed', False):
            img_buf = ro.uncompress(img_buf)

        in_f = BytesIO(img_buf)

        filepath = None
        if not metadata.get('nocache', False) and self.disp_cache is not None:
            # write out buffer to a file for reloadability
            filepath = os.path.join(self.disp_cache, imname)
            if not filepath.lower().endswith('.fits'):
                filepath = filepath + '.fits'
            self.fv.nongui_do(self._write_cache, filepath, img_buf)

        # Create image container
        self.logger.info("opening buffer with FITS reader")
        with pyfits.open(in_f, 'readonly') as fits_f:

            # Seems to be needed otherwise we sometimes get "unparsable card"
            # errors for broken FITS files
            fits_f.verify('fix')

            image = AstroImage.AstroImage(metadata=metadata,
                                          logger=self.logger)
            image.load_hdu(fits_f[num_hdu], fobj=fits_f)
            image.set(name=imname, path=filepath)
            self.logger.info("image name is '%s'" % image.get('name'))

        # Enqueue image to display datasrc
        self.fv.gui_do(self.fv.add_image, imname, image, chname=chname)

        return ro.OK

    def callGlobalPlugin(self, tag, pluginName, methodName, args, kwdargs):
        """Called from Gen2 service 'g2ag' for operations in the
        'guideview' viewer, mostly VGW type operations.
        """

        self.logger.debug("Command received: plugin=%s method=%s args=%s kwdargs=%s tag=%s" % (
                pluginName, methodName, str(args), str(kwdargs), tag))

        # Get object associated with plugin
        obj = self.fv.gpmon.get_plugin(pluginName)

        # Get method we should call
        if not hasattr(obj, methodName):
            raise Gen2Error("No such method '%s' in plugin object %s" % (
                methodName, pluginName))
        method = getattr(obj, methodName)

        return method(*args, **kwdargs)

    def callGlobalPlugin2(self, tag, pluginName, methodName, args, kwdargs):
        """Called from various Gen2 task files for operations in the
        'fitsview' viewer, mostly QDAS type operations.
        """

        self.logger.debug("Command received: plugin=%s method=%s args=%s kwdargs=%s tag=%s" % (
                pluginName, methodName, str(args), str(kwdargs), tag))

        # Get object associated with plugin
        obj = self.fv.gpmon.get_plugin(pluginName)

        # Get method we should call
        if not hasattr(obj, methodName):
            raise Gen2Error("No such method '%s' in plugin object %s" % (
                methodName, pluginName))
        method = getattr(obj, methodName)

        # Two futures, with different lifetimes:
        #
        #   gui_future   handed to the plugin method, and resolved when
        #                the user has finished interacting -- this is the
        #                one carrying the answer back to Gen2
        #   call_future  the call to the plugin method itself, resolved
        #                as soon as that method returns
        #
        # Each callback takes the resolved future as its own argument
        # (`f`).  They used to close over the variable `future`, which is
        # rebound to the second future before either callback can run, so
        # both were handed the call future -- result_cb2 then read that
        # one's value instead of the GUI one's.
        p = Bunch.Bunch()
        gui_future = Future.Future(data=p)
        gui_future.add_callback('resolved',
                                lambda f: self.fv.nongui_do(self.result_cb2,
                                                            f, tag, p))

        call_future = Future.Future(data=p)
        call_future.freeze(method, tag, gui_future, *args, **kwdargs)
        call_future.add_callback('resolved',
                                 lambda f: self.fv.nongui_do(self.result_cb1,
                                                             f, tag, p))

        self.fv.gui_do_future(call_future)
        return ro.OK

    def result_cb1(self, future, tag, data):
        res = self._get_result(future, tag)
        if isinstance(res, Exception):
            errmsg = str(res)
            resdata = { 'gui_done': time.time(), 'result': 'error',
                        'errmsg': errmsg }

            self._rpc_cleanse(resdata)

            self.logger.error("Command (%s) terminated by exception: %s" % (
                tag, errmsg))
            self.monitor.setvals(['g2task'], tag, **resdata)
        else:
            self.logger.debug("Command made it to the GUI interaction: %s" % (
                tag))

    def result_cb2(self, future, tag, data):
        self.logger.debug("Command termination: %s" % (tag))
        res = self._get_result(future, tag)

        if isinstance(res, Exception):
            errmsg = str(res)
            data.update({ 'errmsg': errmsg, 'result': 'error' })
            self.logger.error("Command (%s) terminated by exception: %s" % (
                tag, errmsg))
        else:
            self.logger.debug("Command completed GUI interaction: %s" % (
                tag))

        resdata = { 'gui_done': time.time() }
        resdata.update(data)

        self._rpc_cleanse(resdata)
        self.logger.debug("Result is: %s" % (str(resdata)))

        self.monitor.setvals(['g2task'], tag, **resdata)


    def _get_result(self, future, tag):
        """Fetch a future's value, reporting a failure instead of hiding it.

        Two ways a failure arrives here, and both have been silent:

        * the future was resolved *with* an exception -- ``thaw()`` puts
          the exception there as the value -- which the callers turn
          into an error result for Gen2.  Log the traceback, which is
          otherwise lost by the time only ``str(e)`` is left.
        * ``get_value()`` itself raises.  That exception would escape
          into the worker thread, and from there into
          ``Callback._do_callbacks``, which prints rather than logs
          because a Future carries no logger -- so it would only ever
          reach stdout.

        """
        try:
            res = future.get_value(suppress_exception=True)

        except Exception as e:
            self.logger.error("Command (%s): could not read result: %s" % (
                tag, str(e)), exc_info=True)
            return e

        if isinstance(res, Exception):
            self.logger.error(
                "Command (%s) was resolved with an exception: %s" % (
                    tag, str(res)),
                exc_info=(type(res), res, res.__traceback__))
        return res

    def _rpc_cleanse(self, d):
        # RPC cleansing of return data dictionaries
        for key, val in list(d.items()):
            if isinstance(val, np.integer):
                d[key] = int(val)
            elif isinstance(val, np.floating):
                d[key] = float(val)

    def _write_cache(self, filepath, img_buf):
        self.logger.info("writing cache file: {}".format(filepath))
        try:
            with open(filepath, 'wb') as out_f:
                out_f.write(img_buf)
        except Exception as e:
            self.logger.error("error writing cache file: {}".format(e))

    def _update_session(self, info):
        self.logger.debug("session updated. info=%s" % str(info))
        # fetch allocated instruments
        allocs = info.get('allocs', [])

        self.insnames = [name
                         for name in self.insconfig.getNames(active=True)
                         if name in allocs]
        self.logger.info("allocated instruments: {}".format(str(self.insnames)))

        # List of inst codes we should pay attention to
        self.inscodes = [self.insconfig.getCodeByName(name)
                         for name in self.insnames]
        self.logger.info("allocated inscodes: {}".format(str(self.inscodes)))

        # PROP-ID we should pay attention to
        propid = info.get('propid', None)
        self.logger.info(f"PROP-ID in session is: {propid}")
        self.propid = propid


    #############################################################
    # Methods called when we are notified via monitor of a new
    # FITS file.
    #############################################################

    def display_fitsfile(self, fitspath, frameid=None):
        """Display a FITS image file.  Parameters:
        _fitspath_: path of a FITS file.
        """

        try:
            self.logger.debug("Attempting to display '%s'" % (fitspath))
            image = self.open_fits(fitspath, frameid=frameid,
                                   display_image=True, wait=False)

        except IOError as e:
            self.logger.error("Error opening FITS file '%s': %s" % (
                    fitspath, str(e)))
            return ro.ERROR

        return ro.OK

    def file_notify(self, bnch):
        """
        This gets called when we are being notified of a new file.
        """
        monpath = bnch.path

        # Find out the source of this information by examining the path
        match = regex_frame.match(monpath)
        if not match:
            return

        frameid = match.group(1)
        vals = bnch.value

        if 'fitspath' not in vals:
            return
        filepath = vals['fitspath']
        self.logger.info(f"Notified of new file: {filepath}")

        # check if this frame is from an instrument allocated to our session;
        # if not, don't display it
        if not self._check_frameid(frameid):
            return

        insname = self.insconfig.getNameByFrameId(frameid)
        # Certain instruments for which we don't want to display raw frames
        if insname in ['HSC', 'SPCAM']:
            return

        bnch = Bunch.Bunch(filepath=filepath, frameid=frameid, insname=insname)

        # check if this frame is from a PROP-ID allocated to our session;
        # if not, don't display it
        propid = vals.get('PROP-ID', None)
        self.logger.info("values are: {}".format(str(vals)))
        if propid is not None:
            bnch.propid = propid
            # NOTE: disable check for certain instruments that don't
            # include PROP-ID in prihdr
            if insname not in ['AO188']:
                if not self._check_propid(propid):
                    return

        # file will be loaded in load_images_loop()
        self.queue.put(bnch)

    def arr_fitsinfo(self, payload, name, channels):
        """Called via the monitor if new information becomes available
        about fits images."""

        self.logger.debug("received values '%s'" % str(payload))

        try:
            bnch = Monitor.unpack_payload(payload)

        except Monitor.MonitorError as e:
            self.logger.error("malformed packet '%s': %s" % (
                str(payload), str(e)))
            return

        #self.file_notify(bnch)
        self.fv.nongui_do(self.file_notify, bnch)

    def arr_taskinfo(self, payload, name, channels):
        self.logger.debug("received values '%s'" % str(payload))
        try:
            bnch = Monitor.unpack_payload(payload)

        except Monitor.MonitorError as e:
            self.logger.error("malformed packet '%s': %s" % (
                str(payload), str(e)))
            return

        if 'value' not in bnch:
            # delete (vaccuum) packet
            return
        vals = bnch.value

        if 'task_code' in vals:
            res = vals['task_code']
            # Interpret task results:
            #   task_code == 0 --> OK   task_code != 0 --> ERROR
            if res == 3:
                self.logger.info("Task cancelled (%s)" % bnch.path)
                self.cancel_commands(bnch.path)

    # this one is called if new data becomes available about the session
    def arr_sessinfo(self, payload, name, channels):
        self.logger.debug("received values '%s'" % str(payload))

        try:
            bnch = Monitor.unpack_payload(payload)

        except Monitor.MonitorError as e:
            self.logger.error("malformed packet '%s': %s" % (
                str(payload), str(e)))
            return

        if bnch.path == ('mon.session.%s' % self.session_name):
            info = bnch.value
            self._update_session(info)

    #############################################################
    # Methods called by other Gen2 plugins
    #############################################################

    def play_soundfile(self, filepath, format=None, priority=20):
        """Method called by some Gen2 plugins to play sound through
        the Gen2 sound system.
        """
        self.logger.info("playing sound '{}' to soundsink".format(filepath))
        self.sndsink.playFile(filepath, format=format, priority=priority)

    def get_gen2_status(self, stat_dict):
        return self.status_srv.fetch(stat_dict)

    def __str__(self):
        return 'gen2int'

#END
