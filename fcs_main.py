# -*- coding: utf-8 -*-
"""
Created on Thu May 2 15:50:25 2024

@author: Lars Richter, Tinnefeld Lab

GUI for plotting and analysing PTU files 

!!! Do not save this and all corresponding files on your Desktop (or a folder there)!!!
"""

from PyQt5 import QtWidgets
from PyQt5 import uic
from PyQt5.QtCore import pyqtSignal, pyqtSlot
from pyqtgraph.Qt import QtGui, QtCore
import pyqtgraph as pg
import pyqtgraph.exporters as pgex

import sys
import glob
import os
import ctypes
import numpy as np

import pandas as pd
from scipy.optimize import curve_fit
from datetime import datetime
from tkinter import Tk, filedialog
import matplotlib.pyplot as plt

from fast_histogram import histogram1d
import qdarkstyle

import pqreader_multiharp
import fcs_tools as fcstool

### logging ###
import logging

logger = logging.getLogger('FCS GUI')

file_log_handler = logging.FileHandler('logfile.log')
logger.addHandler(file_log_handler)

# nice output format
formatter = logging.Formatter('%(asctime)s - %(name)s - %(levelname)s - %(message)s')
file_log_handler.setFormatter(formatter)

logger.setLevel('INFO')
### log end ###

dcolors = ["#219ebc", "#fb8500", "#e81e1e", "#ffb703", "#8ecae6"]
dcolors_rgb = [(2, 48, 71), (33, 158, 188), (142, 202, 230), (255, 183, 3), (251, 133, 0)]
dcolors_rgba = [(2, 48, 71, 140), (33, 158, 188, 140), (142, 202, 230, 140), (255, 183, 3, 170), (251, 133, 0, 200)]

# important for setting logo for gui
myappid = 'mycompany.myproduct.subproduct.version' # arbitrary string
ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID(myappid)

# load microtime window from respective file
MicrotimeWindow, MicrotimeBase = uic.loadUiType('microwindow.ui')

class Frontend(QtWidgets.QMainWindow):
    '''
    In Frontend always use SI or mostly-used units, but in backend always use units of macro- or micro-timestamps
    '''
    paramSignal = pyqtSignal(dict)
    loadTCSPCSignal = pyqtSignal()
    computeIntTraceSignal = pyqtSignal(bool)
    computeFCSSignal = pyqtSignal(tuple)
    computesgFCSSignal = pyqtSignal(tuple)
    filterTCSPCSignal = pyqtSignal(np.ndarray, np.ndarray)
    saveROILimitsSignal = pyqtSignal()
    saveFCSdataSignal = pyqtSignal(str, str)
    offsetsgFCSSignal = pyqtSignal(tuple)
    computeMicrotimeSignal = pyqtSignal()
    fitCorrelationSignal = pyqtSignal(float)

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        # load and display main window
        uic.loadUi('main.ui', self)   

        # create instance of microtime window class and create connection
        self.child_win = MicrotimeDialog(self)
        # removes question mark from microtime window
        self.child_win.setWindowFlags(self.child_win.windowFlags() ^ QtCore.Qt.WindowContextHelpButtonHint)
        self.make_connection_micro(self.child_win)

        self.print_message('FCS module initialized')

        self.styles = {"color": 'white', "font-size": "20px"}
        self.pen = pg.mkPen(dcolors[0], width = 3)
        self.pen_fit = pg.mkPen(color = dcolors[3], width = 3)


        self.initialDir = r'Desktop'
        # create a list that contains all ROIs to be added
        self.rois = []
        self.files_dir_yn = False
        self.concatenated = False
        self.fullname = ''
        self.chn = [True, False, False, False] # set default channel 1 to True if it should be plotted

        self.chn_corr = [1, 1]
        # initialize categorization list
        self.categorized = np.array([])
    
        # connect buttons for data saving
        self.saveFCSButton.clicked.connect(lambda: self.save_plot(self.saveFCSButton.objectName()))
        self.savesgFCSButton.clicked.connect(lambda: self.save_plot(self.savesgFCSButton.objectName()))
        self.saveFilteredButton.clicked.connect(lambda: self.save_plot(self.saveFilteredButton.objectName()))
        self.saveRawButton.clicked.connect(lambda: self.save_plot(self.saveRawButton.objectName()))

        # initialize connections for microtime window
        self.openMicroButton.clicked.connect(lambda: self.update_roi(True, False))
        self.openMicroButton.clicked.connect(self.computeMicrotimeSignal.emit)
        
        # for some reason if I want to add the shortcut to a single function, it works in QtDesginer, but not if I have many
        # set up keyboard shortcuts for faster navigation 
        self.shortcut_sgfcs = QtWidgets.QShortcut(QtGui.QKeySequence('s'), self)
        # always saves ROI when shortcut is pressed
        self.shortcut_sgfcs.activated.connect(self.save_roi)
        self.shortcut_sgfcs.activated.connect(self.compute_shrinkinggate)

        self.shortcut_histfit = QtWidgets.QShortcut(QtGui.QKeySequence('d'), self)
        # always saves ROI when shortcut is pressed
        self.shortcut_histfit.activated.connect(self.save_roi)
        self.shortcut_histfit.activated.connect(self.computeMicrotimeSignal.emit)

        # connect micro thresholding checkbox and line edit
        self.microThresholdCheckBox.clicked.connect(lambda: self.microThresholdLineEdit.setEnabled(self.microThresholdCheckBox.isChecked()))


    def emit_param(self):
        params = dict()
        if ((self.files_dir_yn) & (not self.concatenated)): 
            # TODO: handle case if filename contains any dots
            filename = self.FileView.currentItem().text().split('.')[-2]
            self.fullname = self.initialDir + '/' + filename[1:] + '.ptu'
            params['tcspcFilename'] = self.fullname 
        else:
            params['tcspcFilename'] = ''
        params['binwidth'] = float(self.BinLineEdit.text())
        params['FCSPlotMin'] = float(self.FCSMinLineEdit.text())
        params['FCSPlotMax'] = float(self.FCSMaxLineEdit.text())
        params['FCSSteps'] = int(self.FCSStepLineEdit.text())
        params['sgFCSPlotMin'] = float(self.sgFCSMinLineEdit.text())
        params['sgFCSPlotMax'] = float(self.sgFCSMaxLineEdit.text())
        params['sgFCSStep'] = float(self.sgFCSStepLineEdit.text())

        # channels
        params['plotChannel'] = self.chn
        # channels that are selected in the comboboxes to be correlated
        params['corrChannel'] = self.chn_corr

        # microtime threshold
        params['microThresholding'] = self.microThresholdCheckBox.isChecked()
        params['microThresValue'] = float(self.microThresholdLineEdit.text())

        # correct shrinking-gate correlation for SBR
        params['sgFCSBackgroundCorrection'] = self.correctsgFCSCheckbox.isChecked()

        # save desired fit model
        params['fitModel'] = str(self.fitModelComboBox.currentText())

        # send list of slider values for gating
        params['slider_values'] = self.child_win.get_slider_values()

        # my_dict = params
        # with open('params.txt', 'w') as f:
        #     f.write(str(my_dict))
            
        self.paramSignal.emit(params)


    @pyqtSlot(dict)
    def get_backend_param(self, params):
        self.TraceLength = params['traceLength']
        self.chn_phot = params['channelPhotons']
        self.int_mean = params['MeanInt']
        self.int_std = params['StdInt']
        self.length_ns = params['microLength']
        self.child_win.length_micro = self.length_ns        
        for roi in self.child_win.micro_rois:
            roi.setBounds = (0, self.length_ns)


    @pyqtSlot(str)
    def print_message(self, msg):
        # compared to the print method, the time is measured correctly but the frontend 
        # shows the output much delayed
        # should we display stuff here and not in the console?
        modified_msg = str(datetime.now()) + ' ' + msg
        print(modified_msg)
        self.plainTextEdit.appendPlainText(modified_msg)
        logger.info(msg)

        
    def update_channel(self, chnCheckbox):
        # the button number is equal to the ID of the checked box
        chnCheckboxNo = int(chnCheckbox.text()) - 1
        if self.chn[chnCheckboxNo]:
            self.chn[chnCheckboxNo] = False
            self.child_win.sliders[chnCheckboxNo].setEnabled(False)
            self.child_win.gating_labels[chnCheckboxNo].setEnabled(False)
        else: 
            self.chn[chnCheckboxNo] = True
            self.child_win.sliders[chnCheckboxNo].setEnabled(True)
            self.child_win.gating_labels[chnCheckboxNo].setEnabled(True)

        self.activate_gating(False)

        if self.fullname == '':
            self.print_message('No folder for file search selected')
            return

        self.update_plot()


    def select_folder(self):
        # set variable in case that a new directory is set
        # in this case, do not send 'changed list item' signal
        self.newdir = True  
        # empty FileView to make space for new file names
        self.FileView.clear() 
        try:
            root = Tk()
            root.withdraw()
        except OSError:
            logger.error('Directory not set properly')
            return  

        # when choosing a folder for the first time, use the initial directory
        # otherwise use previous one
        if self.files_dir_yn == False:  
            directory = filedialog.askdirectory() 
        else:
            directory = filedialog.askdirectory(initialdir = self.initialDir)
        #set system directory to chosen directory name
        try:
            os.chdir(directory)  
        except OSError:
            logger.error('-- see subsequent info text ---')
            self.print_message('Selected directory cannot be set to be system directory. Most likely this error is caused because you closed the explorer without selecting a directory.')
            return
        self.print_message('List PTU files')
        # change name of label to chosen directory
        self.folderLabel.setText("\u200b".join(directory))
        idx = 0
        # list all files in chosen directory
        for file in glob.glob("*.ptu"):         
            idx += 1
            self.FileView.addItem(str(idx) + '. ' + file) # the list is completed with all the .ptu files
        self.files_dir_yn = True
        # set initial directory to last one used
        self.initialDir = directory

        # reset variable
        self.newdir = False


    # method to increase the currently selected row/ item from the FileView by 1
    def set_next_item(self):
        # get total number of items in list view
        total_items = self.FileView.count()
        # get current row
        crow = self.FileView.currentRow()
        if crow + 1 == total_items:
            self.warningMessageBox('Cannot select subsequent file as the end of the file list was reached')
            return
        
        # disable buttons
        self.offsetsgFCSButton.setEnabled(False)
        self.savesgFCSButton.setEnabled(False)
        self.fitModelComboBox.setEnabled(False)
        self.fitFCSButton.setEnabled(False)
        self.saveFCSButton.setEnabled(False)

        # set next row with row+1
        self.print_message('Next file selected')
        self.FileView.setCurrentRow(crow + 1)


    @pyqtSlot()
    def load_tcspc(self):
        # function only called if new file is selected but not if the same one is chosen
        # differentiate case of a new directory is chosen
        # thus, do not load a file
        if self.newdir:
            self.print_message('Choose new directory')
            return

        self.print_message('Load TCSPC data')
        self.IntensityView.clear()
        self.FCSViewer.clear()
        self.child_win.microtimePlotWidget.clear()

        #### disable check boxes ###
        # enable next file button
        self.nextFileButton.setEnabled(True)
        # enable categorization button
        self.categorizeButton.setEnabled(True)
        # disable correlation buttons
        self.saveFCSButton.setEnabled(False)
        self.fitModelComboBox.setEnabled(False)
        self.fitFCSButton.setEnabled(False)
        self.offsetsgFCSButton.setEnabled(False)
        self.savesgFCSButton.setEnabled(False)


        # reset fit variables
        self.fitted_microtime = False
        self.fitted_microtime_params = np.array([])
        self.fitted_correlation = False
        self.fitted_corr_params = np.array([])

        self.emit_param()

        # log current filename 
        logger.info('Load file: ' + str(self.fullname))

        self.loadTCSPCSignal.emit()
        self.activate_gating(False)
        self.computeIntTraceSignal.emit(True)


    def update_plot(self):   
        try:
            self.vb2.clear()
        except:
            pass
        self.IntensityView.clear()
        self.update_roi(False, True)
        self.computeIntTraceSignal.emit(True)


    @pyqtSlot(list, list)        
    def plot_intensities(self, tbins, countrate):
        try:
            self.vb2.clear()
            self.legend_traceview.clear()
        except:
            pass
        # test if there is any channel containing photons
        if any(self.chn_phot):
            # create intensity view
            self.IntensityView.clear()
            self.print_message('Plot intensity trace')
        else:
            self.print_message('No signal in any of the selected channels')
            return
        # remove ROI from former plot view
        for roi in self.rois:
            self.IntensityView.removeItem(roi)
        self.rois = []
        # add legend before adding the data
        self.legend_traceview = self.IntensityView.addLegend(offset = (-3, 5))
        # self.IntensityView.setBackground('w')
        # loop channels and plot countrate if there is any signal 
        for i in range(len(self.chn)):
            # check if current channel 1) selected for plotting or 2) if amongst the non-empty photon lists
            if (not self.chn[i]) or (not self.chn_phot[i]):
                continue
            pen = pg.mkPen(dcolors[i], width = 3)
            self.IntensityView.plot(tbins[i], countrate[i], pen = pen, name = 'CHN ' + str(i+1) + ': intensity')
        # make plot view nice again
        self.IntensityView.setXRange(0., np.max(self.TraceLength), padding = 0.01)
        self.IntensityView.setLabel("left", "Intensity [kHz]", **self.styles)
        self.IntensityView.setLabel("bottom", "t [s]", **self.styles)
        self.IntensityView.showGrid(x = True, y = True)

        # change font size of tick labels
        font = QtGui.QFont()
        font.setPixelSize(20)
        self.IntensityView.getAxis("bottom").setStyle(tickFont = font)
        self.IntensityView.getAxis("left").setStyle(tickFont = font)
        # change spacing between ticklabels and overall axis label
        # self.IntensityView.getAxis("bottom").setStyle(tickTextOffset = 20)

        # enable and disable buttons
        self.ComputeFCSButton.setEnabled(True)
        self.computesgFCSButton.setEnabled(True)
        self.UpdateTrace.setEnabled(True)
        self.correctsgFCSCheckbox.setEnabled(True)

        if not self.concatenated:
            self.addROIButton.setEnabled(True)
            self.loadROIButton.setEnabled(True)
        else:
            self.FCSViewer.clear()
        self.removeROIButton.setEnabled(False)
        self.saveROIButton.setEnabled(False)
        self.openMicroButton.setEnabled(True)
        self.saveFilteredButton.setEnabled(True)
        self.saveRawButton.setEnabled(True)

        # initialize comboboxes for correlation of channels
        self.correlateChannel1ComboBox.setEnabled(True)
        self.correlateChannel2ComboBox.setEnabled(True)
        for k in range(len(self.chn)):
            if self.chn[k]:
                self.correlateChannel1ComboBox.model().item(k).setEnabled(True)
                self.correlateChannel2ComboBox.model().item(k).setEnabled(True)
            else:
                self.correlateChannel1ComboBox.model().item(k).setEnabled(False)
                self.correlateChannel2ComboBox.model().item(k).setEnabled(False)


    def add_roi(self):
        self.linear_roi = pg.LinearRegionItem([0, 2], bounds = [0., np.max(self.TraceLength)],
                                               brush = dcolors_rgba[2],
                                               hoverBrush = dcolors_rgba[1],
                                               pen = pg.mkPen(dcolors_rgba[3], width = 2),
                                               hoverPen = pg.mkPen(dcolors_rgba[4], width = 2))
        self.IntensityView.addItem(self.linear_roi)
        self.rois.append(self.linear_roi)
        self.addROIButton.setEnabled(False)
        self.removeROIButton.setEnabled(True)
        self.saveROIButton.setEnabled(True)

        self.print_message('Added ROI')
    
    
    def save_roi(self):
        # save selected ROI
        self.update_roi(True, True)
        self.saveROILimitsSignal.emit()
        self.print_message('Export ROI limits')
        # save intensity view to see ROI selection
        self.save_plot('saveROIButton')


    def update_roi(self, gate_macro, gate_micro):
        self.emit_param()
        # macrotime roi
        roilim_macro = np.zeros((0, 2))
        if gate_macro:
            i = 0
            roilim_macro = np.zeros((len(self.rois), 2))
            for roi in self.rois:
                region = roi.getRegion()
                roilim_macro[i] = region
                self.print_message('Set ROI for macrotime covering ' +\
                                str(np.round(region[0], 2)) + '-' +\
                                str(np.round(region[1], 2)) + ' s')
                i += 1

        # microtime roi
        roilim_micro = np.zeros((0, 2))
        if gate_micro:
            i = 0
            roilim_micro = np.zeros((len(self.child_win.micro_rois), 2))
            for roi in self.child_win.micro_rois:
                region = roi.getRegion()
                roilim_micro[i] = region
                self.print_message('Set ROI ' + str(i+1) + ' for microtime covering ' +\
                                str(np.round(region[0], 2)) + '-' +\
                                str(np.round(region[1], 2)) + ' ns')
                i += 1
            
        # send signal
        self.filterTCSPCSignal.emit(roilim_macro, roilim_micro)
        

    def remove_roi(self):
        # removes last added roi
        self.IntensityView.removeItem(self.rois[-1])
        # removes last ROI item from list
        self.rois = self.rois[:-1]        
        self.print_message('Removed last ROI')
        # enabled add roi button again
        self.addROIButton.setEnabled(True)
        self.removeROIButton.setEnabled(False)
        self.saveROIButton.setEnabled(False)
        

    # method to load ROI limits from corresponding CSV file
    # TODO: move method to backend
    def load_roi(self):
        filename = self.fullname[:-4] + '_roi-limits.csv'
        if os.path.isfile(filename):
            self.print_message('Corresponding CSV file with ROI limits exists')
            try:
                roidat = np.loadtxt(filename, delimiter = ",",
                                  dtype = float, skiprows = 1)
            except (OSError, ValueError) as e:
                logger.warning('File entries wrongly formatted or not existing for file')
                self.print_message("File entries wrongly formatted or not existing for file:" + str(filename))
                return
        else:
            self.print_message('No corresponding CSV file found in directory --> cannot load ROI limits')
            return
        # remove all existing ROI items
        for roi in self.rois:
            self.IntensityView.removeItem(roi)
        self.rois = []
        # add new ROI according to data
        try:
            for i in range(roidat.shape[0]):
                self.linear_roi = pg.LinearRegionItem(roidat[i], bounds = [0., np.max(self.TraceLength)],
                                                                brush = dcolors_rgba[2], 
                                                                hoverBrush = dcolors_rgba[1],
                                                                pen = pg.mkPen(dcolors_rgba[3], width = 2),
                                                                hoverPen = pg.mkPen(dcolors_rgba[4], width = 2))
                self.IntensityView.addItem(self.linear_roi)
                self.rois.append(self.linear_roi)
        except IndexError:
            logger.warning('Index Error when loading ROI')
            self.linear_roi = pg.LinearRegionItem(roidat, bounds = [0., np.max(self.TraceLength)])
            self.IntensityView.addItem(self.linear_roi)
            self.rois.append(self.linear_roi) 
        # adjust button settings   
        self.addROIButton.setEnabled(False)
        self.removeROIButton.setEnabled(True)
        self.saveROIButton.setEnabled(True)
        self.openMicroButton.setEnabled(True)
        self.print_message('Loaded ROI limits')
          

    def prepare_correlation(self):
        cet = self.set_n_test_correlation_channels()
        if cet:
            return
        # if correction enabled, select region for background correction
        if self.correctsgFCSCheckbox.isChecked():
            # check if a ROI is set for the signal
            if len(self.rois) == 0:
                self.warningMessageBox('Cannot realize background correction without ROI being set for signal.')
                return
            
            try:
                bkg_region = self.background_roi.getRegion()
                self.print_message('ROI limits for background estimation set to:' + str(bkg_region))
                self.IntensityView.removeItem(self.background_roi)
                del self.background_roi
            except AttributeError:
                self.print_message('Choose window to compute background using the mint-green ROI in the intensitv view. Confirm it by pressing the <<Correlate Standard Correlation>> button in the shrinking-gate window again.')
                self.background_roi = pg.LinearRegionItem([np.max(self.TraceLength) - 2, np.max(self.TraceLength)], brush = pg.hsvColor(42.9/100, 50/100, 1, alpha = 0.4))
                self.IntensityView.addItem(self.background_roi)
                return
        self.print_message('Prepare correlation')
        if not self.concatenated:
            self.update_roi(True, True)
        else: 
            self.emit_param()
        # depending if background shall be considered or not, emit signal
        if self.correctsgFCSCheckbox.isChecked():
            self.computeFCSSignal.emit(bkg_region)
        else:
            self.computeFCSSignal.emit((0., ))

    def compute_shrinkinggate(self):
        cet = self.set_n_test_correlation_channels()
        if cet:
            return
        # if correction enabled, select region for background correction
        if self.correctsgFCSCheckbox.isChecked():

            # check if a ROI is set for the signal
            if len(self.rois) == 0:
                self.warningMessageBox('Cannot realize background correction without ROI being set for signal.')
                return

            try:
                bkg_region = self.background_roi.getRegion()
                self.print_message('ROI limits for background estimation set to:' + str(bkg_region))
                self.IntensityView.removeItem(self.background_roi)
                del self.background_roi
            except AttributeError:
                self.print_message('Choose window to compute background using the mint-green ROI in the intensitv view. Confirm it by pressing the <<Compute>> button in the shrinking-gate window again.')
                self.background_roi = pg.LinearRegionItem([np.max(self.TraceLength) - 2, np.max(self.TraceLength)], brush = pg.hsvColor(42.9/100, 50/100, 1, alpha = 0.4), bounds = [0., np.max(self.TraceLength)])
                self.IntensityView.addItem(self.background_roi)
                return
        self.print_message('Compute shrinking-gate correlation function')
        self.FCSViewer.clear()
        if not self.concatenated:
            self.update_roi(True, True)
        else: 
            self.emit_param()
        # depending if background shall be considered or not, emit signal
        if self.correctsgFCSCheckbox.isChecked():
            self.computesgFCSSignal.emit(bkg_region)
        else:
            self.computesgFCSSignal.emit((0., ))


    def set_n_test_correlation_channels(self):
        # function to set currently chosen channels for correlation
        # plus it does test if the current channels are not empty
        x = self.correlateChannel1ComboBox.currentIndex()
        y = self.correlateChannel2ComboBox.currentIndex()
        self.chn_corr = [x, y]

        if not self.chn_phot[self.chn_corr[0]] or not self.chn_phot[self.chn_corr[1]]:
            self.print_message('Cannot correlate selected channels as one of those channels does not contain any photon arrival times')
            return True
        else:
            return False


    @pyqtSlot(list, np.ndarray, np.ndarray)        
    def plot_sgFCS(self, gatelist, bins, gated_g2):
        try:
            self.FCSViewer.removeItem(self.fit_offset_roi)
            del self.fit_offset_roi
        except:
            pass
        self.FCSViewer.clear()
        # important to add legend before adding the plot
        self.FCSViewer.addLegend(offset = -20, colCount = 2)

        positions = np.linspace(0., 1., len(dcolors_rgb))
        custom_map = pg.ColorMap(positions, dcolors_rgb)
        
        # self.FCSViewer.setBackground('w')

        # cm = pg.colormap.get('viridis')
        colors = custom_map.getLookupTable(start = 0.0, stop = 1.0, nPts = len(gated_g2))
        for i in range(len(gated_g2)):
            pen = pg.mkPen(colors[i], width = 3)
            if (i == 0 or i == len(gated_g2) - 1):
                self.FCSViewer.plot(bins, gated_g2[i],
                                    name = 't_g = ' + str(np.round(gatelist[i], 1)) + ' ns',
                                    pen = pen)
            else:
                self.FCSViewer.plot(bins, gated_g2[i], pen = pen)

        self.FCSViewer.setLogMode(x = True, y = False)
        self.FCSViewer.setXRange(np.log10(bins[0]),
                                  np.log10(bins[-1]),
                                  padding = 0.02)
        self.FCSViewer.setLabel("bottom", u'\u03C4' + ' [s]',  **self.styles)
        self.FCSViewer.setLabel("left", 'g' + '\u207D\u00B2\u207E' + '(' + '\u03C4' + ')', **self.styles)
        self.FCSViewer.showGrid(x = True, y = True)
        self.offsetsgFCSButton.setEnabled(True)
        self.savesgFCSButton.setEnabled(True)
        self.saveFCSButton.setEnabled(False)
        self.fitModelComboBox.setEnabled(False)
        self.fitFCSButton.setEnabled(False)
        self.sg_bins = bins

        # change font size of tick labels
        font = QtGui.QFont()
        font.setPixelSize(20)
        self.FCSViewer.getAxis("bottom").setStyle(tickFont = font)
        self.FCSViewer.getAxis("left").setStyle(tickFont = font)

        self.print_message('Plotted shrinking-gate correlation function')


    def offset_sgfcs(self):
        try:
            region = self.offset_roi.getRegion()
            self.print_message('Offset sgFCS curves according to mean value in window: ' + str(region))
            self.FCSViewer.removeItem(self.offset_roi)
            del self.offset_roi
            self.offsetsgFCSSignal.emit(region)
        except AttributeError:
            self.print_message('Select window to offset curves using the added ROI and confirm it by pressing the same button again')
            self.offset_roi = pg.LinearRegionItem([-4, -3], bounds = [np.log10(np.min(self.sg_bins)), np.log10(np.max(self.sg_bins))],
                                                   brush = dcolors_rgba[2],
                                                   hoverBrush = dcolors_rgba[1],
                                                   pen = pg.mkPen(dcolors_rgba[3], width = 2),
                                                   hoverPen = pg.mkPen(dcolors_rgba[4], width = 2))
            self.FCSViewer.addItem(self.offset_roi)


    @pyqtSlot(np.ndarray, np.ndarray, np.ndarray, float)        
    def plot_correlation(self, bins, g2, g2_err, cf):
        # delete existing roi and empty FCS viewer
        try:
            self.FCSViewer.removeItem(self.fit_offset_roi)
            del self.fit_offset_roi
        except:
            pass
        self.FCSViewer.clear()
        # important to add legend before adding the plot
        self.FCSViewer.addLegend(offset = (-3, 5))
        # create pen with style for error plot
        pen_error = pg.mkPen(dcolors[0], width = 1.0, style = QtCore.Qt.DashLine)
        # plot correlation and error
        self.FCSViewer.plot(bins, g2, pen = self.pen, name = 'Data')
        self.FCSViewer.plot(bins, g2+g2_err, pen = pen_error, name = 'Stdev. error')
        self.FCSViewer.plot(bins, g2-g2_err, pen = pen_error)

        self.FCSViewer.setLogMode(x = True, y = False)
        self.FCSViewer.setXRange(np.log10(float(bins[0])),
                                  np.log10(float(bins[-1])),
                                  padding = 0.02)
        self.FCSViewer.setLabel("bottom", u'\u03C4' + ' [s]',  **self.styles)
        self.FCSViewer.setLabel("left", 'g' + '\u207D\u00B2\u207E' + '(' + '\u03C4' + ')', **self.styles)
        self.print_message('Plotted correlation function')

        self.FCSViewer.showGrid(x = True, y = True)
        # change font size of tick labels
        font = QtGui.QFont()
        font.setPixelSize(20)
        self.FCSViewer.getAxis("bottom").setStyle(tickFont = font)
        self.FCSViewer.getAxis("left").setStyle(tickFont = font)

        self.saveFCSButton.setEnabled(True)
        self.computesgFCSButton.setEnabled(True)
        self.fitModelComboBox.setEnabled(True)
        self.fitFCSButton.setEnabled(True)
        self.offsetsgFCSButton.setEnabled(False)
        self.savesgFCSButton.setEnabled(False)
        self.bins = bins
        self.g2_front = g2
        self.correction_factor = cf

   
    # method for fitting the correlation function
    def fit_correlation(self):
        # check if more than 40 data points used for fit if not abort fitting
        if int(self.FCSStepLineEdit.text()) <= 40:
            self.warningMessageBox('Fit of less than 40 set data points not allowed. Aborted computation!')
            return
        
        # set roi in FCS viewer for determining the offset
        try:
            region = self.fit_offset_roi.getRegion()
            self.print_message('Compute fit of correlation function')
            g2_reduced = self.g2_front[self.bins <= 10**region[1]]
            bins_reduced = self.bins[self.bins <= 10**region[1]]
            g2_reduced = g2_reduced[bins_reduced >= 10**region[0]]
            self.fit_offset = np.mean(g2_reduced) - 1
            self.print_message('Offset fit from 1 by: ' + "{:.2e}".format(self.fit_offset))
            # remove ROI from plot
            self.FCSViewer.removeItem(self.fit_offset_roi)
            del self.fit_offset_roi
            # emit params and send signal to correlate
            self.emit_param()
            self.fitCorrelationSignal.emit(self.fit_offset)
        except AttributeError:
            self.print_message('Select window to offset correlation using the added ROI and confirm it by pressing the <<Fit>> button again')
            minoffset = np.log10(np.min(self.bins))
            maxoffset = np.log10(np.max(self.bins))
            self.fit_offset_roi = pg.LinearRegionItem([maxoffset-1, maxoffset], bounds = [minoffset, maxoffset],
                                                      brush = dcolors_rgba[2],
                                                      hoverBrush = dcolors_rgba[1],
                                                      pen = pg.mkPen(dcolors_rgba[3], width = 2),
                                                      hoverPen = pg.mkPen(dcolors_rgba[4], width = 2))
            self.FCSViewer.addItem(self.fit_offset_roi)

    
    @pyqtSlot(np.ndarray, np.ndarray, np.ndarray, np.ndarray, str)        
    def plot_correlation_fit(self, bins, fit, fit_corr_results, fit_corr_errors, model):
        self.print_message('Plot fit of correlation function')
        self.FCSViewer.plot(bins, fit, pen = self.pen_fit, name = 'Fit')
        if (len(self.rois) != 1 and not self.concatenated):
            self.warningMessageBox('Fit results are not saved if no or more than one ROI are selected! Please adjust the selection.')
            return
        
        self.fitted_correlation = True
        self.print_message('Fitted parameters: ' + str(fit_corr_results))

        if fit_corr_errors[0] == -1:
            self.warningMessageBox('At least fit parameter ' + str(fit_corr_errors[1] + 1) + ' reached one of its bounds! Fit results are not saved.')
            return

        # prepare final array for categorization
        roi_corr_fit = np.append(self.rois[0].getRegion(), (self.int_mean, self.int_std))
        roi_corr_fit = np.append(roi_corr_fit, [str(self.correction_factor), str(self.fit_offset), model])
        roi_corr_fit = np.append(roi_corr_fit, [min(bins), max(bins), bins.shape[0]])
        roi_corr_fit = np.append(roi_corr_fit, fit_corr_results)
        roi_corr_fit = np.append(roi_corr_fit, fit_corr_errors)
        # only saves last fit parameters; use commented code for all fitted params
        self.fitted_corr_params = roi_corr_fit  #np.append(self.fitted_corr_params, roi_corr_fit)


    def save_plot(self, view):
        if view == 'saveFCSButton':
            suffix = 'correlation'
            exporter = pgex.ImageExporter(self.FCSViewer.plotItem) #.scene())
            exporter.parameters()['height'] = 500
        elif view == 'savesgFCSButton':
            suffix = 'shrinking-gate'
            exporter = pgex.ImageExporter(self.FCSViewer.plotItem)
            exporter.parameters()['height'] = 500
        elif (view == 'saveROIButton' or view == 'saveConcatenatedButton'):
            suffix = 'trace'
            exporter = pgex.ImageExporter(self.IntensityView.plotItem)
            exporter.parameters()['height'] = 600
        elif view == 'saveFilteredButton':
            # TODO add export of current microtime view
            suffix = 'trace'
            exporter = pgex.ImageExporter(self.IntensityView.plotItem)
            exporter.parameters()['height'] = 600
            

        self.saveFCSdataSignal.emit(view, self.initialDir)
        
        if  view == 'saveRawButton':
            return
        
        if not self.concatenated:
            filename = self.fullname[:-4] + '_' + suffix + '.png'
        else:
            filename = self.initialDir + '/concatenated-' + suffix + '.png'
        
        exporter.parameters()['background'] = 'white'
        exporter.export(filename)
        self.print_message('Plot exported to ' + filename)
        

    # activates gating LED
    @pyqtSlot(bool)        
    def activate_gating(self, plot):
        self.update_roi(False, True)
        for i in range(len(self.chn)):
            if self.chn[i] and self.child_win.sliders[i].value() > 0:
                self.set_led(True)
                self.print_message('Activated microtime gating')
                break
            else:
                self.set_led(False)

        # clear FCS view
        self.FCSViewer.clear()

        if plot:
            self.computeIntTraceSignal.emit(True)



    def set_led(self, state):
        if state:
            string = 'QPushButton {background-color: ' + dcolors[0] + '; color: white;}'
            self.gatingButton.setText('Gating active')
            self.gatingButton.setEnabled(True)
        else:
            string = 'QPushButton {background-color: black; color: qdarkstyle.colorsystem.Gray.B70;}'
            self.gatingButton.setText('Gating inactive')
            self.gatingButton.setEnabled(False)
        self.gatingButton.setStyleSheet(string)


    def categorize_file(self):
        self.update_roi(True, True)
        radiobutton = self.categorizeButtonGroup.checkedButton()
        # initialize string with filename and categorization
        contents = '\n' + self.fullname + ';' + str(radiobutton.text()) 
        # check if roi exists
        # if so, add roi limits and number of photons to categorization
        if len(self.rois) == 1:
            roi_int = np.append(self.rois[0].getRegion(), (self.int_mean, self.int_std))
            for element in roi_int:
                contents += ';' + str(element)


        # check if the correlation function was fitted
        if self.fitted_correlation:
            contents += '; correlation'
            for element in self.fitted_corr_params:
                contents += ';' + str(element)

        # gather information for categorization of current file
        if len(self.categorized) == 0:
            self.categorized = [contents]
        else:
            self.categorized.append(contents)

        self.print_message('File categorized')
        self.set_next_item()


    def warningMessageBox(self, text):
        self.print_message(text)
        msg = QtWidgets.QMessageBox()
        msg.setIcon(QtWidgets.QMessageBox.Warning)
        # setting message for Message Box
        msg.setText(text)
        # setting Message box window title
        msg.setWindowTitle("Warning")
        # declaring buttons on Message Box
        msg.setStandardButtons(QtWidgets.QMessageBox.Ok)
        # start the app
        retval = msg.exec_()
    

    def closeEvent(self, event, *args, **kwargs):
        if len(self.categorized) > 0:
            dt = str(datetime.now()).split(' ')
            date = dt[0]
            time = dt[1].split('.')[0]
            time = time.replace(':', '-')
            filename = self.initialDir + r'\\_categorization_' + date + '_' + time + '.txt'
            # save categorization
            # np.savetxt(filename, self.categorized, delimiter = ';', header = 'file;category', comments = '', fmt ='% s')
            # Writing to a file
            with open(filename, 'w') as f:
                f.writelines(self.categorized)
            self.print_message('Categorization saved to ' + filename)
        self.print_message('FCS module closed')        
        super().closeEvent(event, *args, **kwargs)
        app.quit()
        
        
    def make_connection(self, backend):
        backend.plotTCSPCSignal.connect(self.plot_intensities)
        backend.plotFCSSignal.connect(self.plot_correlation)
        backend.paramSignal.connect(self.get_backend_param)
        backend.plotsgFCSSignal.connect(self.plot_sgFCS)
        backend.printSignal.connect(self.print_message)
        backend.plotMicrotimeSignal.connect(self.plot_microtime)
        backend.plotCorrelationFitSignal.connect(self.plot_correlation_fit)



####################################################################
### Microtime window (frontend part) ####
####################################################################

    @pyqtSlot(list, list)        
    def plot_microtime(self, timebins, microcounts):
        # plot microtime of given file
        self.child_win.microtimePlotWidget.clear()
        self.child_win.microtimePlotWidget.show()
        self.micro_legend = self.child_win.microtimePlotWidget.addLegend(offset = (-3, 5))
        self.child_win.microtimePlotWidget.setLogMode(x = False, y = True)

        n = 0
        # loop channels and plot countrate if there is any signal 
        for m in range(len(self.chn)):
            # check if current channel 1) selected for plotting or 2) if amongst the non-empty photon lists
            if (not self.chn[m]) or (not self.chn_phot[m]):
                continue
            pen = pg.mkPen(dcolors[m], width = 3)
            microplot = np.where(microcounts[n] == 0, 0.1, microcounts[n])
            self.child_win.microtimePlotWidget.plot(timebins[n], microplot, pen = pen, name = 'CHN ' + str(m+1))
            n =+ 1
        # microcounts_short = microcounts[0][microcounts[0] > 0]
        self.child_win.microtimePlotWidget.setLabel("left", "Counts", **self.styles)
        self.child_win.microtimePlotWidget.setLabel("bottom", "t [ns]", **self.styles)
        self.child_win.microtimePlotWidget.showGrid(x = True, y = True)
                    
        self.child_win.show()  
        self.child_win.microtimePlotWidget.setEnabled(True)

        for roi in self.child_win.micro_rois:
            self.child_win.microtimePlotWidget.addItem(roi)

        # TODO
        # change this in order to choose first channel larger than zero
        # e.g. by testing the two lists with True, False etc.
        # quite crucial when working with A647N for example
        self.micro_bins = timebins[0]
        self.micro_values = microcounts[0]
        self.print_message('Opened microtime plot in separate window')


    def make_connection_micro(self, micro_window):
        micro_window.printFCSGUISignal.connect(self.print_message)
        micro_window.gatingSignal.connect(self.activate_gating)


class Backend(QtCore.QObject):

    paramSignal = pyqtSignal(dict)
    printSignal = pyqtSignal(str)
    plotTCSPCSignal = pyqtSignal(list, list)
    plotFCSSignal = pyqtSignal(np.ndarray, np.ndarray, np.ndarray, float)
    fitFCSSignal = pyqtSignal()
    plotMicrotimeSignal = pyqtSignal(list, list)
    plotsgFCSSignal = pyqtSignal(list, np.ndarray, np.ndarray)
    plotCorrelationFitSignal = pyqtSignal(np.ndarray, np.ndarray, np.ndarray, np.ndarray, str)

    """
    Signals
    
    - paramSignal:
         To: [frontend]
         Description: 
             

        
    """
    
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.length = []
        self.countrate_mean = []
        self.countrate_std = []
        self.length_micro = 25
        self.DEBUG = False
        self.channelPhotons = False
        self.concated = False #pointer if data are from concatenated trace
        self.chn_photons = [False, False, False, False]


    def emit_param(self):
        params = dict()
        params['traceLength'] = self.length
        params['channelPhotons'] = self.chn_photons
        params['MeanInt'] = self.countrate_mean
        params['StdInt'] = self.countrate_std
        params['microLength'] = self.length_micro

        self.paramSignal.emit(params)
        
        
    @pyqtSlot(dict)
    def get_frontend_param(self, params):        
        # updates parameters according to what is input in the GUI
        self.tcspcfilename = params['tcspcFilename']
        self.tcspc_binning = params['binwidth']
        self.FCS_plot_min = params['FCSPlotMin']
        self.FCS_plot_max = params['FCSPlotMax']
        self.FCS_plot_steps = params['FCSSteps']
        self.gate_start = params['sgFCSPlotMin']
        self.gate_end = params['sgFCSPlotMax']
        self.gate_step = params['sgFCSStep']
        self.chn_plot = params['plotChannel']
        self.channnel_corr = params['corrChannel']

        # microthresholding params
        self.micro_thresholding = params['microThresholding']
        self.micro_thres_value = params['microThresValue']

        # shall shrinking-gate correlation be corrected for SBR
        self.correct_sgFCS = params['sgFCSBackgroundCorrection']

        # get desired model for fitting
        self.fit_model = params['fitModel']

        # receive slider values
        self.value_sliders = params['slider_values']


    @pyqtSlot()
    def open_tcspc(self):   
        # for documentation purposes:
        # generally, there is a list for each the micro- and the macrotimes containing four elements for the 
        # four detection channels, each element itself is a np.array()
        # load PTU file using pqreader
        data = pqreader_multiharp.load_ptu(self.tcspcfilename)

        # save macro time tag float for later conversion
        self.tagFloat = data[3]['timestamps_unit']
        self.length_micro = self.tagFloat * 1e9
        self.units_micro = data[3]['nanotimes_unit']
        all_macro = data[0]
        all_micro = data[2]
        if self.DEBUG:
            #extract excitation power from tag list, there are actually A LOT of information about the setup saved (filters, dichros, alignment positions etc.)
            taglist = data[3]['tags']['LSDDevice']['data']
            power_index = taglist.find('Intensity3')
            self.printSignal.emit('Laser power at 530 nm: ' + taglist[power_index+37:power_index+44])

        pos_x = data[3]['tags']['ImgHdr_X0']['value']
        pos_y = data[3]['tags']['ImgHdr_Y0']['value']
        pos_z = data[3]['tags']['ImgHdr_Z0']['value']
        dims = data[3]['tags']['ImgHdr_Dimensions']['value'] 
        if dims == 1:
            self.printSignal.emit('Point measurement performed at: ' + 'x = ' + str(pos_x) + ' um , y = ' + str(pos_y) + ' um , z = ' + str(pos_z) + ' um')
        elif dims == 2:
            self.printSignal.emit('Line measurement started at: ' + 'x = ' + str(pos_x) + ' um , y = ' + str(pos_y) + ' um , z = ' + str(pos_z) + ' um')
        elif dims == 3:
            self.printSignal.emit('Image acquisition started at: ' + 'x = ' + str(pos_x) + ' um, y = ' + str(pos_y) + ' um , z = ' + str(pos_z) + ' um')

        ### filter by channel ###
        # initialize counter and arrays
        self.macro = []
        self.micro = []
        self.chn_photons = [False, False, False, False]

        # loop through all channels and filter accordingly
        for i in range(len(self.chn_plot)):
            # initialize list of photon counts per channel 
            self.macro.append([])
            self.micro.append([])
            # check for case without any photons detected
            if not i in data[1]:
                self.printSignal.emit('PTU file without signal in channel ' + str(i+1))
                continue
            self.channelPhotons = True
            # filter by current channel
            self.macro[i] = all_macro[data[1] == i]
            self.micro[i] = all_micro[data[1] == i]
            # self.printSignal.emit('Channel ' + str(i+1) + ': ' + format(len(self.macro[i]), ',d') + ' photons')
            self.chn_photons[i] = True


    @pyqtSlot(bool)
    def compute_intensity_trace(self, plot):

        # initialize lists
        self.length = []
        binlist = []
        countrates = []
        # loop channels and compute countrates
        for i in range(len(self.chn_plot)):
        # catch case if channel is empty or it shall not be plotted
            if (not self.chn_photons[i]) or (not self.chn_plot[i]):
                self.length.append(0.)
                binlist.append(0.)
                countrates.append(0.)
                continue
            length, bins, countrate = self.histogram_macrotimes(self.macro_filtered[i])
            self.length.append(length)
            binlist.append(bins)
            countrates.append(countrate)

        # do some statistics on filtered ROI
        self.countrate_mean = [len(photons) for photons in self.macro_filtered]
        self.countrate_std = [np.std(cr) for cr in countrates]
        # return results
        self.emit_param()
        if plot:
            self.plotTCSPCSignal.emit(binlist, countrates)
    

    def histogram_macrotimes(self, macrotimes):
        # function to histogram macrotimes
        # compute length of trace if possible, catch exception when previously channels where empty
        try:
            length = macrotimes[-1] * self.tagFloat
        except IndexError:
            return 0, [], []
        # histogram in channel
        bins = np.arange(macrotimes[0] * self.tagFloat, length, self.tcspc_binning)
        n_bins = len(bins)
        counts = histogram1d(macrotimes, bins = n_bins,
                            range = (macrotimes[0], macrotimes[-1]))
        countrate = counts / (self.tcspc_binning * 1e3) # convert to countrate in kHz
        return length, bins, countrate
    

    @pyqtSlot(np.ndarray, np.ndarray)
    def filter_tcspc(self, roilim_macro, roilim_micro):
        # initializes lists for filtered data
        self.macro_filtered = [[], [], [], []]
        self.micro_filtered = [[], [], [], []]

        # filter for macrotime roi
        self.filter_for_macro(roilim_macro)
        # filter for microtime rois
        if max(self.value_sliders) > 0:
            self.filter_for_micro(roilim_micro)

        for i in range(len(self.chn_plot)):
            if self.chn_plot[i]:
                self.printSignal.emit('Channel ' + str(i+1) + ': got ' + str(format(len(self.macro_filtered[i]), ',d')) + ' photons from a total of ' + str(format(len(self.macro[i]), ',d')) + ' after filtering.')

        # shift arrays according to the first element in each channel to arrive
        # important to not shift all lists seperately to its minimum as it was done previously
        element_one = [x[0] for x in self.macro_filtered if len(x) > 0]
        min_roi_one = min(element_one)
        self.macro_filtered = [x - min_roi_one if len(x) > 0 else np.array([]) for x in self.macro_filtered]

        # get ROI stats after filtering
        self.compute_intensity_trace(False)


    # filter for macrotimes defined by ROI set in IntensityView
    # important: both macro- and microtimes will be filtered accordingly; do not mix because of the naming
    def filter_for_macro(self, roilim_macro):
        self.roilim_macro = roilim_macro
        self.roilim_mts = self.roilim_macro / self.tagFloat #convert units of seconds to unit of macro timestamps
        # loop channels and compute countrates
        for j in range(len(self.chn_plot)):
            # catch case if channel is empty or it shall not be plotted
            if (not self.chn_photons[j] or not self.chn_plot[j]):
                # leave array unaltered
                continue
            macro_raw = np.copy(self.macro[j])
            micro_raw = np.copy(self.micro[j])

            # what happens if you do not have a ROI
            if roilim_macro.shape[0] == 0:
                # TODO do as below when appending data
                self.micro_filtered[j] = micro_raw
                self.macro_filtered[j] = macro_raw
                continue

            for i in range(roilim_macro.shape[0]):
                # filter for upper limit
                micro_filtered = micro_raw[macro_raw <= self.roilim_mts[i, 1]]
                macro_filtered = macro_raw[macro_raw <= self.roilim_mts[i, 1]]
                # filter for lower limit
                micro_filtered = micro_filtered[macro_filtered >= self.roilim_mts[i, 0]]
                macro_filtered = macro_filtered[macro_filtered >= self.roilim_mts[i, 0]]
                # comment this section as there will only be one roi if the code went thst far
                # depending on number of ROIs decide what to do with filtered photons
                # if i > 0:
                #     micro_filtered_final = np.append(micro_filtered_final, micro_filtered)
                #     macro_filtered = macro_filtered - macro_filtered[0] + (self.macro_offset/self.tagFloat) + macro_filtered_final[-1]
                #     macro_filtered_final = np.append(macro_filtered_final, macro_filtered)
                # else:
                    # micro_filtered_final = micro_filtered
                    # macro_filtered_final = macro_filtered

            self.micro_filtered[j] = micro_filtered
            self.macro_filtered[j] = macro_filtered



    # now, filter for microtimes defined by ROI set in microtime window
    # important: both macro- and microtimes will be filtered accordingly; do not mix because of the naming
    def filter_for_micro(self, roilim_micro):
        self.roilim_micro = roilim_micro
        self.roilim_micro_microunit = self.roilim_micro * 1e-9 / self.units_micro #convert units of nanoseconds to unit of micro timestamps
        # loop channels and compute countrates
        k = 0
        for j in range(len(self.chn_plot)):
            # catch case if channel is empty or it shall not be plotted
            if (not self.chn_photons[j] or not self.chn_plot[j]):
                continue

            macro_after_macro_filter = np.copy(self.macro_filtered[j])
            micro_after_macro_filter = np.copy(self.micro_filtered[j])

            # what happens if you do not have a ROI or gating is deactivated for this channel
            if roilim_micro.shape[0] == 0 or self.value_sliders[k] == 0:
                k += 1
                continue

            for i in range(roilim_micro.shape[0]):
                if i == self.value_sliders[k] - 1:
                    # filter for upper limit
                    macro_temp = macro_after_macro_filter[micro_after_macro_filter <= self.roilim_micro_microunit[i, 1]]
                    micro_temp = micro_after_macro_filter[micro_after_macro_filter <= self.roilim_micro_microunit[i, 1]]
                    # filter for lower limit
                    macro_temp = macro_temp[micro_temp >= self.roilim_micro_microunit[i, 0]]
                    micro_temp = micro_temp[micro_temp >= self.roilim_micro_microunit[i, 0]]
                    # depending on number of ROIs decide what to do with filtered photons
                    # if i > 0:
                    #     self.micro_filtered[j] = np.append(self.micro_filtered[j], micro_temp)
                    #     self.macro_filtered[j] = np.append(self.macro_filtered[j], macro_temp)
                    # else:
                    self.micro_filtered[j] = micro_temp
                    self.macro_filtered[j] = macro_temp
            
            k += 1


    def save_roi_limits(self):
        filename = self.tcspcfilename[:-4] + '_roi-limits.csv'
        # save roi limits
        content = np.column_stack((self.roilim_macro[:, 0], self.roilim_macro[:, 1]))
        np.savetxt(filename, content, delimiter=',',
                   header = 'lower limit, upper limit', comments = '')


    # function performing the correlation of the two channels, also averaging the final result
    def correlate(self, macro_one, macro_two):
        # sort arrays 
        macro_one = np.sort(macro_one)
        macro_two = np.sort(macro_two)

        if ((not (np.diff(macro_one) >= 0).all()) or (not (np.diff(macro_two) >= 0).all())):
            self.printSignal.emit('Difference of photon arrival times not always positive or zero. Cannot correlate.')
            return
        
        # setup correlation bins
        correlation_end = self.FCS_plot_max / self.tagFloat
        length_correlation = int(np.ceil(np.log2(correlation_end)))       
        CorrelationBinNumber = length_correlation
        CorrelationBins = np.array([0])
        correlators = int(self.FCS_plot_steps / CorrelationBinNumber)
        if correlators % 2 != 0:
            correlators += 1
        for i in range(CorrelationBinNumber):               
            for j in range(correlators):
                CorrelationBins = np.append(CorrelationBins, CorrelationBins[-1]+2**i) 
        logbinsfloat = CorrelationBins
        
        # setup result arrays
        g2_raw = np.zeros((2, len(logbinsfloat) - 1))
        g2_error_raw = np.zeros((2, len(logbinsfloat) - 1))

        # correlate
        for i in range(2):
            try:
                g2_raw[i], g2_error_raw[i] = fcstool.pcorrelate(macro_one, macro_two, logbinsfloat, normalize = True)
            except ZeroDivisionError:
                self.printSignal.emit('Not sufficient photons for correlation -> use smaller upper bound')
                logger.warning('Correlation not possible due to insufficient photons')
                return
            if self.channnel_corr[0] == self.channnel_corr[1]:
                g2_raw[1] = g2_raw[0]
                g2_error_raw[1] = g2_error_raw[0]
                break
            else:
                if i == 0:
                    save_macro = macro_one
                    macro_one = macro_two
                    macro_two = save_macro

        # compute mean from two correlations
        self.g2 = np.mean(g2_raw, axis = 0)
        g2_error = 0.5 * np.sqrt(g2_error_raw[0]**2 + g2_error_raw[1]**2)
        
        # compute the center for between each bin and the subsequent one 
        self.correlation_bin_centers = (logbinsfloat[:-1] + np.diff(logbinsfloat) / 2) * self.tagFloat
        # return results
        return self.correlation_bin_centers, self.g2, g2_error


    @pyqtSlot(tuple)
    def compute_correlation(self, bkg_region):
        # TODO on demand plot both correlations seperately
        # read correlation channels
        c1 = self.channnel_corr[0]
        c2 = self.channnel_corr[1]
        # set photon arrays
        macro_one = np.copy(self.macro_filtered[c1])
        if c1 == c2:
            macro_two = np.copy(macro_one)
        else:
            macro_two = np.copy(self.macro_filtered[c2])

        self.correlation_bin_centers, self.g2, g2_error = self.correlate(macro_one, macro_two)

        # do statistics
        self.n_correlated_photons = [len(macro_one), len(macro_two)]
        self.printSignal.emit('Correlated ' + format(self.n_correlated_photons[0], ',d') + ' (CHN ' + str(c1 + 1) +\
            ') with ' + format(self.n_correlated_photons[1], ',d') + ' (CHN ' + str(c2 + 1) +  ') photons')

        # correct according to SBR
        correction = 1
        if self.correct_sgFCS:
            self.printSignal.emit('Correct for SBR')
            roi_end = self.roilim_macro[0, 1]
            roi_start = self.roilim_macro[0, 0]
            # if autocorrelation
            if c1 == c2: 
                # compute intensity of signal
                countrate = self.n_correlated_photons[0] / (roi_end - roi_start)
                # do computation for background
                # lower limit
                df_bkg_1 = self.macro[c1][self.macro[c1] >= (bkg_region[0] / self.tagFloat)] # filters data for channel 1 according to the set background ROI
                # upper limit
                df_bkg_1 = df_bkg_1[df_bkg_1 <= (bkg_region[1] / self.tagFloat)] # filters data for channel 1 according to the set background ROI
                countrate_bkg = len(df_bkg_1) / (bkg_region[1] - bkg_region[0])
            # no autocorrelation
            else:
                # compute intensity of signal
                countrate = np.sum(self.n_correlated_photons) / (roi_end - roi_start)
                # do computation for background
                # lower limit
                df_bkg_1 = self.macro[c1][self.macro[c1] >= (bkg_region[0] / self.tagFloat)] # filters data for channel 1 according to the set background ROI
                df_bkg_2 = self.macro[c2][self.macro[c2] >= (bkg_region[0] / self.tagFloat)] # filters data for channel 2 according to the set background ROI
                # upper limit
                df_bkg_1 = df_bkg_1[df_bkg_1 <= (bkg_region[1] / self.tagFloat)] # filters data for channel 1 according to the set background ROI
                df_bkg_2 = df_bkg_2[df_bkg_2 <= (bkg_region[1] / self.tagFloat)] # filters data for channel 2 according to the set background ROI
                countrate_bkg = (len(df_bkg_1) + len(df_bkg_2)) / (bkg_region[1] - bkg_region[0])

            correction = countrate / (countrate - countrate_bkg)  
            self.printSignal.emit('Countrate signal [kHz]: ' + str(np.round(countrate*1e-3, 2)) + '\n Countrate background [kHz]: ' + str(np.round(countrate_bkg*1e-3, 2)) + '\n Applied correction factor: ' + str(np.round(correction, 5)))
            self.g2 = ((self.g2 - 1) * correction**2) + 1

        # slice results for set lower limit
        correlation_start = self.FCS_plot_min
        self.g2 = self.g2[self.correlation_bin_centers >= correlation_start]
        g2_error = g2_error[self.correlation_bin_centers >= correlation_start]
        self.correlation_bin_centers = self.correlation_bin_centers[self.correlation_bin_centers >= correlation_start]
       
        # send results to frontend
        self.printSignal.emit('Actual vs. set bin number: ' + str(len(self.correlation_bin_centers)) + ' vs. ' + str(self.FCS_plot_steps))
        self.plotFCSSignal.emit(self.correlation_bin_centers, self.g2, g2_error, correction)


    # method computing fit of correlation function
    @pyqtSlot(float)
    def compute_correlation_fit(self, correlation_fit_offset):
        model = self.fit_model
        a_guess = np.mean(self.g2[0:5]) - correlation_fit_offset - 1

        if model == 'Monoexponential - stretched':
            def fit_correlation_decay(t, a, kc, gamma):
                fit_corr_decay = a * np.exp(-(kc * t)**gamma)
                fit_fct = 1.0 + correlation_fit_offset + fit_corr_decay
                return fit_fct

            # initial guess
            p0 = [a_guess, 1 / np.mean(self.correlation_bin_centers), 1]
            # fit boundaries
            bounds = [[0, 1 / (10 * self.correlation_bin_centers[-1]), 0.1], [10 * a_guess, 1 / (0.1 * self.correlation_bin_centers[0]), 10]]

        elif model == 'Biexponential':
            def fit_correlation_decay(t, a, kc1, b, kc2):
                fit_corr_decay = a * np.exp(-kc1 * t) + b * np.exp(-kc2 * t)
                fit_fct = 1.0 + correlation_fit_offset + fit_corr_decay
                return fit_fct

            # initial guess
            p0 = [a_guess / 2, 1 / np.mean(self.correlation_bin_centers[:len(self.correlation_bin_centers) // 2]),
                   a_guess / 2, 1 / np.mean(self.correlation_bin_centers[len(self.correlation_bin_centers) // 2:])]
            # fit boundaries
            bounds = [[0, 1 / (self.correlation_bin_centers[len(self.correlation_bin_centers) // 2]), 0, 1 / (10 * self.correlation_bin_centers[-1])],
                       [10 * a_guess, 1 / (0.1 * self.correlation_bin_centers[0]), 10 * a_guess, 1 / (self.correlation_bin_centers[len(self.correlation_bin_centers) // 2])]]

        elif model == 'Monoexponential':
            def fit_correlation_decay(t, a, kc):
                fit_corr_decay = a * np.exp(-kc * t)
                fit_fct = 1.0 + correlation_fit_offset + fit_corr_decay
                return fit_fct

            # initial guess
            p0 = [a_guess, 1 / np.mean(self.correlation_bin_centers)]
            # fit boundaries
            bounds = [[0, 1 / (10 * self.correlation_bin_centers[-1])], [10 * a_guess, 1 / (0.1 * self.correlation_bin_centers[0])]]

        else:
            self.printSignal.emit('Fit model not existent in backend.')
            return

        # fit data using least-squares estimator
        corr_fit_popt, corr_fit_pcov = curve_fit(fit_correlation_decay, self.correlation_bin_centers, self.g2,
                                                  p0, bounds = bounds)
        # compute std error
        corr_fit_std = np.sqrt(np.diag(corr_fit_pcov))

        # get fitted function according to data
        fitted_correlation = fit_correlation_decay(self.correlation_bin_centers, *corr_fit_popt)
        # check if fit boundary was reached for one of the variables
        for i in range(len(corr_fit_popt)):
            if corr_fit_popt[i] / (1e-5 + bounds[0][i]) <= 1.0 or corr_fit_popt[i] / (1e-5 + bounds[1][i]) >= 1.0:
                corr_fit_std = np.array([-1, i])
                break
        
        # emit results
        self.plotCorrelationFitSignal.emit(self.correlation_bin_centers, fitted_correlation, corr_fit_popt, corr_fit_std, self.fit_model)


    @pyqtSlot(tuple)
    def compute_sgfcs(self, bkg_region):
        # setup correlation bins
        correlation_end = self.FCS_plot_max / self.tagFloat
        length_correlation = int(np.ceil(np.log2(correlation_end)))       
        CorrelationBinNumber = length_correlation
        CorrelationBins = np.array([0])
        correlators = int(self.FCS_plot_steps / CorrelationBinNumber)
        if correlators % 2 != 0:
            correlators += 1
        for i in range(CorrelationBinNumber):               
            for j in range(correlators):
                CorrelationBins = np.append(CorrelationBins, CorrelationBins[-1]+2**i) 
        logbinsfloat = CorrelationBins
        logbins = np.copy(logbinsfloat) * self.tagFloat
        
        ### shrinking-gate correlation ###
        self.gates = []
        for i in range(int((self.gate_end - self.gate_start) / self.gate_step) + 1 ):
            self.gates.append((self.gate_start + (i * self.gate_step)))

        micromax = []
        c1 = self.channnel_corr[0]
        c2 = self.channnel_corr[1]
        for i in range(len(self.channnel_corr)):
            # compute argmax of microtime histogram to know offset value for microtime gating
            # use unfiltered photon data for this, to have a larger number of photons/ better estimation statistics
            cchn = self.channnel_corr[i]
            len_micro = np.max(self.micro[cchn])
            microbins = np.arange(0.0, len_micro, 0.1) #compute in microbin units
            n_microbins = len(microbins)
            microcounts = histogram1d(self.micro[cchn], bins = n_microbins,
                                range = (0.0, len_micro))
            # compute time of maximum histogram count
            micromax.append(microbins[np.argmax(microcounts)])
            # debug
            if self.DEBUG:
                self.printSignal.emit('Microtime offset in microtime units: ' + str(micromax))
                self.printSignal.emit('Microtime units: ' + str(self.units_micro))
            # break loop if both channels are the same
            if c1 == c2:
                micromax.append(micromax[0])
                break

        # creates the dataframe for gating depending on correlation channels are the same or not
        if c1 == c2:    
            df_photons_1 = pd.DataFrame({'Macro': self.macro_filtered[c1], 'Micro' : self.micro_filtered[c1]})
            df_photons_2 = df_photons_1
            # create dataframe if background correction wanted
            if self.correct_sgFCS:
                df_bkg_1 = pd.DataFrame({'Macro': self.macro[c1], 'Micro' : self.micro[c1]})
                df_bkg_2 = df_bkg_1
        else:
            df_photons_1 = pd.DataFrame({'Macro': self.macro_filtered[c1], 'Micro' : self.micro_filtered[c1]})
            df_photons_2 = pd.DataFrame({'Macro': self.macro_filtered[c2], 'Micro' : self.micro_filtered[c2]})
            # create dataframe if background correction wanted
            if self.correct_sgFCS:
                df_bkg_1 = pd.DataFrame({'Macro': self.macro[c1], 'Micro' : self.micro[c1]})
                df_bkg_2 = pd.DataFrame({'Macro': self.macro[c2], 'Micro' : self.micro[c2]})

        # filter according to microtime threshold
        if self.micro_thresholding:
            df_photons_1 = df_photons_1[df_photons_1['Micro'] < (micromax[0] + self.micro_thres_value * (1e-9 / self.units_micro))]
            df_photons_2 = df_photons_2[df_photons_2['Micro'] < (micromax[1] + self.micro_thres_value * (1e-9 / self.units_micro))]


        # compute correlation for gated data
        self.gated_g2 = np.zeros((len(self.gates), len(logbins) - 1))
        self.n_correlated_photons = np.zeros((len(self.gates), 2))
        countrates = []
        countrates_bkg_plot = []
        correction = []

        for j in range(len(self.gates)):   
            df_photons_1 = df_photons_1[df_photons_1['Micro'] >= (micromax[0] + self.gates[j] * (1e-9 / self.units_micro))] # filters data for channel 1 according to the microtime threshold
            df_photons_2 = df_photons_2[df_photons_2['Micro'] >= (micromax[1] + self.gates[j] * (1e-9 / self.units_micro))] # filters data for channel 2 according to the microtime threshold
            GatedMacro_1 = np.copy(df_photons_1['Macro'].to_numpy())
            GatedMacro_2 = np.copy(df_photons_2['Macro'].to_numpy())

            if self.correct_sgFCS:
                roi_end = self.roilim_macro[0, 1]
                roi_start = self.roilim_macro[0, 0]

                self.printSignal.emit('Correct for SBR')
                # do computation for signal
                if c1 == c2:  
                    countrates.append(len(GatedMacro_1) / (roi_end - roi_start) * 1e-3)
                else:
                    countrates.append((len(GatedMacro_1) + len(GatedMacro_2))/ (roi_end - roi_start)* 1e-3)

                # do computation for background
                # lower limit
                df_bkg_1 = df_bkg_1[df_bkg_1['Macro'] >= (bkg_region[0] / self.tagFloat)] # filters data for channel 1 according to the set background ROI
                df_bkg_2 = df_bkg_2[df_bkg_2['Macro'] >= (bkg_region[0] / self.tagFloat)] # filters data for channel 2 according to the set background ROI
                # upper limit
                df_bkg_1 = df_bkg_1[df_bkg_1['Macro'] <= (bkg_region[1] / self.tagFloat)] # filters data for channel 1 according to the set background ROI
                df_bkg_2 = df_bkg_2[df_bkg_2['Macro'] <= (bkg_region[1] / self.tagFloat)] # filters data for channel 2 according to the set background ROI

                df_bkg_1 = df_bkg_1[df_bkg_1['Micro'] >= (micromax[0] + self.gates[j] * (1e-9 / self.units_micro))] # filters data for channel 1 according to the microtime threshold
                df_bkg_2 = df_bkg_2[df_bkg_2['Micro'] >= (micromax[1] + self.gates[j] * (1e-9 / self.units_micro))] # filters data for channel 2 according to the microtime threshold
                GatedMacro_Bkg1 = np.copy(df_bkg_1['Macro'].to_numpy())
                GatedMacro_Bkg2 = np.copy(df_bkg_2['Macro'].to_numpy())

                if c1 == c2:  
                    countrates_bkg_plot.append(len(GatedMacro_Bkg1) / (bkg_region[1] - bkg_region[0]) * 1e-3)
                else:
                    countrates_bkg_plot.append((len(GatedMacro_Bkg1) + len(GatedMacro_Bkg2)) / (bkg_region[1] - bkg_region[0]) * 1e-3)

            self.n_correlated_photons[j, 0] = len(GatedMacro_1)
            self.n_correlated_photons[j, 1] = len(GatedMacro_2)
            self.printSignal.emit('Filtered for t_g = ' + str(np.round(self.gates[j], 3)) + ' s correlating ' +\
                                   format(int(self.n_correlated_photons[j, 0]), ',d')  + ' (CHN ' + str(self.channnel_corr[0]+1) +\
                                    ') with ' + format(int(self.n_correlated_photons[j, 1]), ',d') + ' (CHN ' + str(self.channnel_corr[1]+1) +  ') photons')

            # correlation of the remaining photons
            try: 
                self.correlation_bin_centers, G2Shrinking, _ = self.correlate(GatedMacro_1, GatedMacro_2)
            except ValueError:
                self.printSignal.emit('No photons left for correlation after microtime gating and shrinking-gate filtering.')
                return 
                              
            # set value within sg-FCS list 
            self.gated_g2[j] = G2Shrinking     

        # correct according to SBR
        if self.correct_sgFCS:
            fig2, ax2 = plt.subplots()
            for i in range(len(self.gates)):
                correction.append(countrates[i] / (countrates[i] - countrates_bkg_plot[i]))  
                self.gated_g2[i] = ((self.gated_g2[i] - 1) * correction[i]**2) + 1
            ax2.scatter(self.gates, countrates, color = 'k', label = 'Signal') 
            ax2.scatter(self.gates, countrates_bkg_plot, color = 'blue', marker = 'd', label = 'Background') 
            secax = ax2.twinx()  # instantiate a second Axes that shares the same x-axis
            secax.scatter(self.gates, correction, color = 'red', marker = 'x', label = 'Correction') 
            ax2.grid()
            ax2.set(xlabel='t_g [ns]', ylabel='countrate [kHz]')
            ax2.legend(loc = 'upper center')
            secax.set_ylabel('Correction factor', color = 'red')
            plt.show()


        # slice results for set lower limit
        correlation_start = self.FCS_plot_min
        gated_g2_filtered = []
        for j in range(len(self.gates)):   
            gated_g2_filtered.append(self.gated_g2[j][self.correlation_bin_centers >= correlation_start])
        self.correlation_bin_centers = self.correlation_bin_centers[self.correlation_bin_centers >= correlation_start]
        self.gated_g2 = np.array(gated_g2_filtered)

        # send results to frontend
        self.printSignal.emit('Actual vs. set bin number: ' + str(len(self.correlation_bin_centers)) + ' vs. ' + str(self.FCS_plot_steps))
        self.plotsgFCSSignal.emit(self.gates, self.correlation_bin_centers, self.gated_g2)



    @pyqtSlot(tuple)
    def compute_offset(self, region):
        # computes the mean value of the plotted lines within a chosen ROI and computes the corresponding offset to 1.0 
        # this offset is substracted from all data subsequently 
        self.printSignal.emit('Compute sgFCS offset')
        log10 = np.log10(self.correlation_bin_centers)
        logcut = log10[log10 < region[1]]

        for i in range(len(self.gates)):   
            data = self.gated_g2[i][log10 < region[1]]
            data = data[logcut > region[0]]
            offset = np.mean(data) - 1
            self.gated_g2[i] = self.gated_g2[i] - offset
        
        self.plotsgFCSSignal.emit(self.gates, self.correlation_bin_centers, self.gated_g2)



    def compute_microhist(self):
        # microtime histogram 
        microbins = []
        microcounts = []
        for i in range(len(self.chn_plot)):
            # check for empty channel or if channel should not even be plotted
            if not self.chn_plot[i] or not self.chn_photons[i]:
                continue

            micromax = np.max(self.micro_filtered[i])
            microbins.append(np.arange(0.0, micromax * self.units_micro / 1e-9, self.units_micro / 1e-9))
            n_microbins = len(microbins[-1])
            microcounts.append(histogram1d(self.micro_filtered[i], bins = n_microbins,
                                range = (np.min(self.micro_filtered[i]), micromax)))
            
        self.plotMicrotimeSignal.emit(microbins, microcounts)
        
    @pyqtSlot(str, str)
    def saveFCSdata(self, sender, dir):
        if self.concated:
            filename = dir + '/concatenated-'
        else:
            filename = self.tcspcfilename[:-4] + '_'

        if sender == 'saveFCSButton':
            # save FCS data
            content = np.column_stack((self.correlation_bin_centers, self.g2))
            content = np.vstack((np.zeros((2, 2)), content))
            for i in range(2):
                content[i, 0] = self.channnel_corr[i] + 1
                content[i, 1] = self.n_correlated_photons[i]
            head = 'Lower bound [s]: ' + str(self.FCS_plot_min) +\
                   '; upper bound [s]: ' + str(self.FCS_plot_max) +\
                   '; step no.: ' + str(self.FCS_plot_steps) 
            filename = filename + 'FCS-data_chn-' + str(int(content[0, 0]))  + '-vs-' + str(int(content[1, 0])) + '.csv'

        elif sender == 'savesgFCSButton':
            # save sgFCS data
            content = np.zeros((len(self.correlation_bin_centers) + 3, len(self.gated_g2) + 1))
            for i in range(2):
                content[i, 0] = self.channnel_corr[i] + 1
            content[0:2, 1:] = self.n_correlated_photons.T
            content[2, 1:] = np.array(self.gates)
            content[3:, 0] = self.correlation_bin_centers
            content[3:, 1:] = np.array(self.gated_g2).T
            head = 'Lower bound [s]: ' + str(self.FCS_plot_min) +\
                   '; upper bound [s]: ' + str(self.FCS_plot_max) +\
                   '; step no.: ' + str(self.FCS_plot_steps) +\
                   '; t_g min [ns]: ' + str(self.gate_start) +\
                   '; t_g max [ns]: ' + str(self.gate_end) +\
                   '; t_g step [ns]: ' + str(self.gate_step) 
            filename = filename + 'sgFCS-data_chn-' + str(int(content[0, 0]))  + '-vs-' + str(int(content[1, 0])) + '.csv'
        
        elif sender == 'saveRawButton':
            # save raw intensity trace
            n_chn = 0
            len_array = int(np.max(self.length) / self.tcspc_binning) + 1

            for k in range(len(self.chn_plot)):
                if self.chn_plot[k]:
                    n_chn += 1
            if n_chn == 0:
                self.printSignal('Cannot save intensity trace without a channel being selected.')
                return
            i = 0
            for k in range(len(self.chn_plot)):
                if self.chn_plot[k]:
                    _, bins, countrate = self.histogram_macrotimes(self.macro[k])
                    bins = np.array(bins)

                    if i == 0:
                        content = np.zeros((len_array + 1, 2*n_chn))

                    content[0, 2*i] = k+1
                    content[0, 1+2*i] = k+1
                    content[1:len(bins)+1, 2*i] = bins.T
                    content[1:len(bins)+1, 1+2*i] = np.array(countrate).T
                    i += 1

            
            head = 'Time binning [s]: ' + str(self.tcspc_binning) 
            filename = filename + 'intensities-raw.csv'

        elif sender == 'saveFilteredButton':
            # save filtered intensity trace
            n_chn = 0
            for k in range(len(self.chn_plot)):
                if self.chn_plot[k]:
                    n_chn += 1
            if n_chn == 0:
                self.printSignal('Cannot save intensity trace without a channel being selected.')
                return
            i = 0
            for k in range(len(self.chn_plot)):
                if self.chn_plot[k]:
                    _, bins, countrate = self.histogram_macrotimes(self.macro_filtered[k])
                    if i == 0:
                        content = np.zeros((len(bins) + 2, 2*n_chn))
                    content[0, 2*i] = k+1
                    content[0, 1+2*i] = k+1
                    content[1:, 2*i] = np.array(bins).T
                    content[1:, 1+2*i] = np.array(countrate).T
                    i += 1
            head = 'Time binning [s]: ' + str(self.tcspc_binning) 
            filename = filename + 'intensities-filtered.csv'

        else:
            return
        
        np.savetxt(filename, content, delimiter=',',
                   header = head, comments = '')
        self.printSignal.emit('Saved data to: ' + filename)


    def make_connection(self, frontend):
        frontend.paramSignal.connect(self.get_frontend_param)
        frontend.loadTCSPCSignal.connect(self.open_tcspc) 
        frontend.computeIntTraceSignal.connect(self.compute_intensity_trace)
        frontend.computeFCSSignal.connect(self.compute_correlation)
        frontend.computesgFCSSignal.connect(self.compute_sgfcs)
        frontend.filterTCSPCSignal.connect(self.filter_tcspc)
        frontend.saveROILimitsSignal.connect(self.save_roi_limits)
        frontend.saveFCSdataSignal.connect(self.saveFCSdata)
        frontend.offsetsgFCSSignal.connect(self.compute_offset)
        frontend.computeMicrotimeSignal.connect(self.compute_microhist)
        frontend.fitCorrelationSignal.connect(self.compute_correlation_fit)



class MicrotimeDialog(MicrotimeBase, MicrotimeWindow):

    gatingSignal = pyqtSignal(bool)
    printFCSGUISignal = pyqtSignal(str)

    def __init__(self, parent = None):   
        MicrotimeBase.__init__(self, parent)
        self.setupUi(self)
        self.micro_rois = []
        self.micro_rois_text = []
        self.sliders = [self.gatingSlider1, self.gatingSlider2, self.gatingSlider3, self.gatingSlider4]
        self.gating_labels = [self.gatingLabel_chn1, self.gatingLabel_chn2, self.gatingLabel_chn3, self.gatingLabel_chn4]
        self.slider_values = [0, 0, 0, 0]

        self.gatingSlider1.setEnabled(True)
        self.gatingLabel_chn1.setEnabled(True)

        self.length_micro = 25

    # gives the set number of ROIs for gating
    def get_slider_values(self):
        values = []
        for slider in self.sliders:
            if slider.isEnabled():
                values.append(slider.value())
        return values


    def set_micro_gate(self, sliders_max):
        sliders_max = max(self.get_slider_values())
        font = QtGui.QFont()
        font.setPixelSize(15)
        # test for max value of sliders as well as the previous state saved in self.micro_rois 
        if sliders_max == 0:
            # remove ROI(s) from plot view
            for roi in self.micro_rois:
                self.microtimePlotWidget.removeItem(roi)
            self.micro_rois = []
        elif sliders_max == 1:
            # check previous state
            if len(self.micro_rois) == 0:
                # add roi #1
                micro_roi = pg.LinearRegionItem([1, 16], bounds= (0, self.length_micro), 
                                                brush = dcolors_rgba[2],
                                                hoverBrush = dcolors_rgba[1],
                                                pen = pg.mkPen(dcolors_rgba[3], width = 2),
                                                hoverPen = pg.mkPen(dcolors_rgba[4], width = 2))                
                self.microtimePlotWidget.addItem(micro_roi)
                self.micro_rois.append(micro_roi)

                text = pg.TextItem('Gate 1', color = 'white')
                self.microtimePlotWidget.addItem(text)
                text.setPos(1, 3)
                text.setFont(font)
                self.micro_rois_text.append(text)
                micro_roi.sigRegionChanged.connect(lambda: self.update_position_roilabel(micro_roi))

            elif len(self.micro_rois) == 2:
                # remove last ROI from plot view
                self.microtimePlotWidget.removeItem(self.micro_rois[-1])
                self.micro_rois = [self.micro_rois[0]]
        elif sliders_max == 2:
            if len(self.micro_rois) == 1:
                # add roi #2
                micro_roi = pg.LinearRegionItem([26, 41], bounds= (0, self.length_micro),
                                                brush = dcolors_rgba[1],
                                                hoverBrush = dcolors_rgba[2],
                                                pen = pg.mkPen(dcolors_rgba[3], width = 2),
                                                hoverPen = pg.mkPen(dcolors_rgba[4], width = 2))
                self.microtimePlotWidget.addItem(micro_roi)
                self.micro_rois.append(micro_roi)

                text = pg.TextItem('Gate 2', color = 'white')
                self.microtimePlotWidget.addItem(text)
                text.setPos(26, 3)
                text.setFont(font)
                self.micro_rois_text.append(text)
                micro_roi.sigRegionChanged.connect(lambda: self.update_position_roilabel(micro_roi))


    def update_position_roilabel(self, sending_roi):
        pos = sending_roi.getRegion()
        for k in range(len(self.micro_rois)):
            if sending_roi == self.micro_rois[k]:
                self.micro_rois_text[k].setPos(pos[0], 3)


    def closeEvent(self, event, *args, **kwargs):
        self.gatingSignal.emit(True)
        self.printFCSGUISignal.emit('Closed microtime plot')
        self.hide()


        
if __name__ == "__main__":
    app = QtWidgets.QApplication([])
    darkstylesheet = qdarkstyle.load_stylesheet_pyqt5()
    app.setStyleSheet(darkstylesheet)
    icon_path = r'logo.png'
    app.setWindowIcon(QtGui.QIcon(icon_path))
    
    worker = Backend()    
    gui = Frontend()

    worker.make_connection(gui)
    gui.make_connection(worker) 

    gui.emit_param()
    worker.emit_param()

    # gui.show()
    gui.showMaximized() 

    print(datetime.now(), 'FCS module running')
    ret = app.exec_()
    sys.exit(ret)
    

