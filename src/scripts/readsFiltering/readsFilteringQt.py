# -*- coding: utf-8 -*-

# Form implementation generated from reading ui file 'readsFiltering.ui'
#
# Created by: PyQt5 UI code generator 5.10.1
#
# WARNING! All changes made in this file will process lost!

from PyQt5 import QtCore, QtGui, QtWidgets
from PyQt5.QtWidgets import QFileDialog 
from PyQt5.QtWidgets import QMessageBox


import sys
import os
import dataclasses


# GRACy's bundled conda bins must be on PATH before any tool runs (issue #33):
# tools are invoked by absolute path, but wrappers such as varscan shell out to a
# bare `java` internally. See src/scripts/utils/toolpath.py.
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "utils"))
from toolpath import ensure_tool_path
# The window scales as a whole on high-DPI displays (#108).
import uiscale
import batch
# The batch runs off the GUI thread (#138, as #126 does for assembly).
import qtbatch
# The pipeline itself, run without a window (#133, ADR-0007).
import readsfilteringpipeline
import scratchfolder
from readpairs import accepted_names, get_prefix, pair_reads


class Ui_Form(object):
	def setupUi(self, Form,installationDirectory):
		ensure_tool_path(installationDirectory)
		Form.setObjectName("Reads filtering tool")
		Form.resize(1160, 718)
		self.label_2 = QtWidgets.QLabel(Form)
		self.label_2.setGeometry(QtCore.QRect(440, 10, 261, 20))
		self.label_2.setObjectName("label_2")
		self.outputFolderEntry = QtWidgets.QLineEdit(Form)
		self.outputFolderEntry.setGeometry(QtCore.QRect(440, 30, 251, 32))
		self.outputFolderEntry.setAlignment(QtCore.Qt.AlignRight|QtCore.Qt.AlignTrailing|QtCore.Qt.AlignVCenter)
		self.outputFolderEntry.setObjectName("outputFolderEntry")
		self.label_3 = QtWidgets.QLabel(Form)
		self.label_3.setGeometry(QtCore.QRect(440, 80, 241, 20))
		self.label_3.setObjectName("label_3")
		self.label_4 = QtWidgets.QLabel(Form)
		self.label_4.setGeometry(QtCore.QRect(440, 150, 271, 20))
		self.label_4.setObjectName("label_4")
		self.label_5 = QtWidgets.QLabel(Form)
		self.label_5.setGeometry(QtCore.QRect(440, 220, 241, 20))
		self.label_5.setObjectName("label_5")
		self.label_6 = QtWidgets.QLabel(Form)
		self.label_6.setGeometry(QtCore.QRect(440, 290, 241, 20))
		self.label_6.setObjectName("label_6")
		self.label_7 = QtWidgets.QLabel(Form)
		self.label_7.setGeometry(QtCore.QRect(440, 360, 241, 20))
		self.label_7.setObjectName("label_7")
		self.label_8 = QtWidgets.QLabel(Form)
		self.label_8.setGeometry(QtCore.QRect(20, 430, 241, 20))
		self.label_8.setObjectName("label_8")
		self.recodingFileEntry = QtWidgets.QLineEdit(Form)
		self.recodingFileEntry.setGeometry(QtCore.QRect(440, 100, 251, 32))
		self.recodingFileEntry.setAlignment(QtCore.Qt.AlignRight|QtCore.Qt.AlignTrailing|QtCore.Qt.AlignVCenter)
		self.recodingFileEntry.setObjectName("recodingFileEntry")
		self.bowtieIndexEntry = QtWidgets.QLineEdit(Form)
		self.bowtieIndexEntry.setGeometry(QtCore.QRect(440, 170, 251, 32))
		self.bowtieIndexEntry.setAlignment(QtCore.Qt.AlignRight|QtCore.Qt.AlignTrailing|QtCore.Qt.AlignVCenter)
		self.bowtieIndexEntry.setObjectName("bowtieIndexEntry")
		self.adapter1Entry = QtWidgets.QLineEdit(Form)
		self.adapter1Entry.setGeometry(QtCore.QRect(440, 240, 251, 32))
		self.adapter1Entry.setText("")
		self.adapter1Entry.setAlignment(QtCore.Qt.AlignRight|QtCore.Qt.AlignTrailing|QtCore.Qt.AlignVCenter)
		self.adapter1Entry.setObjectName("adapter1Entry")
		self.adapter2Entry = QtWidgets.QLineEdit(Form)
		self.adapter2Entry.setGeometry(QtCore.QRect(440, 310, 251, 32))
		self.adapter2Entry.setText("")
		self.adapter2Entry.setAlignment(QtCore.Qt.AlignRight|QtCore.Qt.AlignTrailing|QtCore.Qt.AlignVCenter)
		self.adapter2Entry.setObjectName("adapter2Entry")
		self.logTextArea = QtWidgets.QTextEdit(Form)
		self.logTextArea.setGeometry(QtCore.QRect(20, 460, 901, 241))
		self.logTextArea.setObjectName("logTextArea")
		self.frame = QtWidgets.QFrame(Form)
		self.frame.setGeometry(QtCore.QRect(850, 30, 291, 231))
		self.frame.setFrameShape(QtWidgets.QFrame.StyledPanel)
		self.frame.setFrameShadow(QtWidgets.QFrame.Raised)
		self.frame.setObjectName("frame")
		self.humanReadsRemovalCheckbox = QtWidgets.QCheckBox(self.frame)
		self.humanReadsRemovalCheckbox.setGeometry(QtCore.QRect(30, 20, 201, 25))
		self.humanReadsRemovalCheckbox.setObjectName("humanReadsRemovalCheckbox")
		self.adaptersTrimmingCheckbox = QtWidgets.QCheckBox(self.frame)
		self.adaptersTrimmingCheckbox.setGeometry(QtCore.QRect(30, 60, 191, 25))
		self.adaptersTrimmingCheckbox.setObjectName("adaptersTrimmingCheckbox")
		self.sampleNameRecodingCheckbox = QtWidgets.QCheckBox(self.frame)
		self.sampleNameRecodingCheckbox.setGeometry(QtCore.QRect(30, 100, 259, 25))
		self.sampleNameRecodingCheckbox.setObjectName("sampleNameRecodingCheckbox")
		self.readsDeduplicationCheckbox = QtWidgets.QCheckBox(self.frame)
		self.readsDeduplicationCheckbox.setGeometry(QtCore.QRect(30, 140, 231, 25))
		self.readsDeduplicationCheckbox.setObjectName("readsDeduplicationCheckbox")
		self.merlinReferenceAlignmentCheckbox = QtWidgets.QCheckBox(self.frame)
		self.merlinReferenceAlignmentCheckbox.setGeometry(QtCore.QRect(30, 180, 259, 25))
		self.merlinReferenceAlignmentCheckbox.setObjectName("merlinReferenceAlignmentCheckbox")
		self.label_9 = QtWidgets.QLabel(Form)
		self.label_9.setGeometry(QtCore.QRect(860, 10, 161, 21))
		self.label_9.setObjectName("label_9")
		self.label_10 = QtWidgets.QLabel(Form)
		self.label_10.setGeometry(QtCore.QRect(940, 460, 201, 211))
		self.label_10.setText("")
		self.label_10.setPixmap(QtGui.QPixmap(installationDirectory+"src/GUI/IconsFinal/filtering.jpg"))
		self.label_10.setObjectName("label_10")
		self.outputFolderButton = QtWidgets.QPushButton(Form)
		self.outputFolderButton.setGeometry(QtCore.QRect(700, 30, 112, 32))
		self.outputFolderButton.setObjectName("outputFolderButton")
		self.recodingButton = QtWidgets.QPushButton(Form)
		self.recodingButton.setGeometry(QtCore.QRect(700, 100, 112, 32))
		self.recodingButton.setObjectName("recodingButton")
		self.bowtieIndexButton = QtWidgets.QPushButton(Form)
		self.bowtieIndexButton.setGeometry(QtCore.QRect(700, 170, 112, 32))
		self.bowtieIndexButton.setObjectName("bowtieIndexButton")
		self.runButton = QtWidgets.QPushButton(Form)
		self.runButton.setGeometry(QtCore.QRect(940, 670, 201, 32))
		self.runButton.setObjectName("runButton")
		# #417: whether Trim Galore trims poly-G tails. Auto lets GRACy decide per sample (polygdecision).
		self.polyGLabel = QtWidgets.QLabel(Form)
		self.polyGLabel.setGeometry(QtCore.QRect(700, 360, 141, 20))
		self.polyGLabel.setObjectName("polyGLabel")
		self.polyGCombo = QtWidgets.QComboBox(Form)
		self.polyGCombo.setGeometry(QtCore.QRect(700, 380, 112, 28))
		self.polyGCombo.setObjectName("polyGCombo")
		self.polyGCombo.addItems(["Auto", "On", "Off"])
		self.numThreadsCombo = QtWidgets.QComboBox(Form)
		self.numThreadsCombo.setGeometry(QtCore.QRect(440, 380, 90, 28))
		self.numThreadsCombo.setObjectName("numThreadsCombo")
		self.numThreadsCombo.addItem("")
		self.numThreadsCombo.addItem("")
		self.numThreadsCombo.addItem("")
		self.numThreadsCombo.addItem("")
		self.numThreadsCombo.addItem("")
		self.numThreadsCombo.addItem("")
		self.numThreadsCombo.addItem("")
		self.numThreadsCombo.addItem("")
		self.numThreadsCombo.addItem("")
		self.numThreadsCombo.addItem("")
		self.numThreadsCombo.addItem("")
		self.numThreadsCombo.addItem("")
		self.numThreadsCombo.addItem("")
		self.numThreadsCombo.addItem("")
		self.numThreadsCombo.addItem("")
		self.numThreadsCombo.addItem("")
		self.numThreadsCombo.addItem("")
		self.numThreadsCombo.addItem("")
		self.numThreadsCombo.addItem("")
		self.numThreadsCombo.addItem("")
		self.numThreadsCombo.addItem("")
		self.numThreadsCombo.addItem("")
		self.numThreadsCombo.addItem("")
		self.numThreadsCombo.addItem("")
		self.selectedFilesArea = QtWidgets.QTextEdit(Form)
		self.selectedFilesArea.setGeometry(QtCore.QRect(20, 30, 271, 381))
		self.selectedFilesArea.setObjectName("selectedFilesArea")
		self.selectFilesButton = QtWidgets.QPushButton(Form)
		self.selectFilesButton.setGeometry(QtCore.QRect(300, 30, 112, 32))
		self.selectFilesButton.setObjectName("selectFilesButton")
		self.label = QtWidgets.QLabel(Form)
		self.label.setGeometry(QtCore.QRect(20, 10, 101, 20))
		self.label.setObjectName("label")

		self.retranslateUi(Form)
		QtCore.QMetaObject.connectSlotsByName(Form)

		#Addition to GUI generated by Qt designer

		self.outputFolderButton.clicked.connect(self.selectOutputFolder)
		self.selectFilesButton.clicked.connect(self.selectFiles)
		self.recodingButton.clicked.connect(self.selectRecodingFile)
		self.bowtieIndexButton.clicked.connect(self.selectBowtieIndex)
		self.runButton.clicked.connect(lambda:self.runTool(installationDirectory))
		self.recodingFileEntry.setReadOnly(True)
		self.outputFolderEntry.setReadOnly(True)
		self.bowtieIndexEntry.setReadOnly(True)
		self.batch = None
		qtbatch.guard_close(Form, lambda: self.batch is not None and self.batch.running)

	onlyfiles = []
	def selectOutputFolder(self):
		folderName = QFileDialog.getExistingDirectory(None, "Select output folder","./")
		if folderName:   # a cancelled dialog leaves the entry as it was (#150)
			self.outputFolderEntry.setText(folderName)

	def selectFiles(self):
		# The chosen files are paired by name, not by position; if any can't be paired, the whole
		# selection is refused, naming them (#145).
		self.selectedFilesArea.clear()
		self.onlyfiles = []
		filenames,__ = QFileDialog.getOpenFileNames(None, "Select paired end fastq files","./","*.fastq *.fq")
		pairs, problems = pair_reads(filenames)
		if problems:
			msg = QMessageBox()
			msg.setIcon(QMessageBox.Warning)
			msg.setText("Some of the selected files couldn't be paired")
			msg.setWindowTitle("Warning")
			msg.setDetailedText("\n".join(problems) + "\n\n" + accepted_names())
			msg.setStandardButtons(QMessageBox.Ok)
			msg.exec_()
			return
		self.onlyfiles = pairs
		for a, _ in pairs:
			self.selectedFilesArea.append(get_prefix(a))

	def refreshTextArea(self,selected):
		self.selectedFilesArea.clear()
		for item in self.onlyfiles:
			if "_1.fastq" in item[0]:

				if (item[0].replace("_1.fastq","").split("/"))[-1] == selected:
					self.selectedFilesArea.append((item[0].replace("_1.fastq","").split("/")[-1])+"  <--- ")
				else:
					self.selectedFilesArea.append((item[0].replace("_1.fastq","").split("/")[-1]))
			if "R1_001.fastq" in item[0]:
				if (item[0].replace("_R1_001.fastq","").split("/"))[-1] == selected:
					self.selectedFilesArea.append((item[0].replace("_R1_001.fastq","").split("/"))[-1]+"  <---")
				else:
					self.selectedFilesArea.append((item[0].replace("_R1_001.fastq","").split("/"))[-1])
			if "_1.fq" in item[0]:
				if (item[0].replace("_1.fq","").split("/"))[-1] == selected:
					self.selectedFilesArea.append((item[0].replace("_1.fq","").split("/"))[-1]+"  <---")
				else:
					self.selectedFilesArea.append((item[0].replace("_1.fq","").split("/"))[-1])
			if "R1_001.fq" in item[0]:
				if (item[0].replace("_R1_001.fq","").split("/"))[-1] == selected:
					self.selectedFilesArea.append((item[0].replace("_R1_001.fq","").split("/"))[-1]+"  <---")
				else:
					self.selectedFilesArea.append((item[0].replace("_R1_001.fq","").split("/"))[-1])

	def selectRecodingFile(self):
		filename, __ = QFileDialog.getOpenFileName(None,"Select recoding file","./")
		if len(filename)>2:
			self.recodingFileEntry.setText(filename)

	def selectBowtieIndex(self):
		filename, __ = QFileDialog.getOpenFileName(None,"Select human bowtie2 index","./","*.rev.1.bt2")

		if len(filename)>2:
			self.bowtieIndexEntry.setText(filename)

	def runTool(self,installationDirectory):
		# The pipeline runs headless (#133, ADR-0007); this window passes it the read pairs it paired
		# and the run settings from its widgets, and shows what it reports.
		settings = readsfilteringpipeline.RunSettings(
			threads=int(self.numThreadsCombo.currentText()),
			batch_dir=self.outputFolderEntry.text(),
			host_removal=self.humanReadsRemovalCheckbox.isChecked(),
			name_recoding=self.sampleNameRecodingCheckbox.isChecked(),
			trimming=self.adaptersTrimmingCheckbox.isChecked(),
			deduplication=self.readsDeduplicationCheckbox.isChecked(),
			merlin_alignment=self.merlinReferenceAlignmentCheckbox.isChecked(),
			installation_directory=installationDirectory,
			scratch_dir=None,   # each batch gets its own, below (#144)
			adapter1=self.adapter1Entry.text(),
			adapter2=self.adapter2Entry.text(),
			poly_g=self.polyGCombo.currentText().lower(),
			bowtie_index=self.bowtieIndexEntry.text(),
			recoding_file=self.recodingFileEntry.text())

		problems = readsfilteringpipeline.check_inputs(self.onlyfiles, settings)
		if problems:
			msg = QMessageBox()
			msg.setIcon(QMessageBox.Warning)
			msg.setText(problems[0].text)
			msg.setWindowTitle("Warning")
			msg.setDetailedText(problems[0].detail)
			msg.setStandardButtons(QMessageBox.Ok)
			msg.exec_()
			return

		def job(log, on_sample):
			# The pipeline deletes *.bam and moves <sample>* files out of its scratch folder, so it
			# never works in a folder of the user's: a fresh one inside the output folder, removed
			# when the batch ends, finished or crashed (#144).
			with scratchfolder.fresh(settings.batch_dir, "readsfiltering") as scratch:
				return readsfilteringpipeline.filter_batch(
					self.onlyfiles, dataclasses.replace(settings, scratch_dir=scratch),
					log=log, on_sample=on_sample)

		self.batch = qtbatch.Batch(job)
		self.batch.line.connect(self.showLine)
		self.batch.sample.connect(lambda pair: self.refreshTextArea(get_prefix((pair[0].split("/"))[-1])))
		self.batch.finished.connect(self.batchFinished)
		self.batch.crashed.connect(self.batchCrashed)
		self.setRunning(True)
		self.batch.start()

	def setRunning(self, running):
		"""While a batch runs, nothing that would change it can be touched (#138)."""
		for widget in (self.runButton, self.selectFilesButton, self.numThreadsCombo, self.humanReadsRemovalCheckbox,
		               self.adaptersTrimmingCheckbox, self.sampleNameRecodingCheckbox, self.readsDeduplicationCheckbox,
		               self.merlinReferenceAlignmentCheckbox, self.adapter1Entry, self.adapter2Entry,
		               self.recodingFileEntry, self.recodingButton, self.outputFolderEntry, self.outputFolderButton,
		               self.bowtieIndexEntry, self.bowtieIndexButton, self.polyGCombo):
			widget.setEnabled(not running)
		self.runButton.setText("Running\u2026" if running else "Run")

	def showLine(self, line):
		print(line)
		self.logTextArea.append(line)

	def batchFinished(self, results):
		self.setRunning(False)
		msg = QMessageBox()
		msg.setIcon(QMessageBox.Information if all(r.ok for r in results) else QMessageBox.Warning)
		msg.setWindowTitle("Reads filtering finished")
		msg.setText(batch.format_summary(results))
		msg.setStandardButtons(QMessageBox.Ok)
		msg.exec_()

	def batchCrashed(self, error, trace):
		self.setRunning(False)
		qtbatch.report_crash(self.showLine, "Reads filtering", error, trace)

	def retranslateUi(self, Form):
		_translate = QtCore.QCoreApplication.translate
		Form.setWindowTitle(_translate("Form", "Reads filtering tool"))
		self.label_2.setText(_translate("Form", "Output folder"))
		self.outputFolderEntry.setText(_translate("Form", ""))
		self.label_3.setText(_translate("Form", "Recoding file"))
		self.label_4.setText(_translate("Form", "Host reference bowtie2 index"))
		self.label_5.setText(_translate("Form", "Adapter 1"))
		self.label_6.setText(_translate("Form", "Adapter 2"))
		self.label_7.setText(_translate("Form", "Number of threads"))
		self.polyGLabel.setText(_translate("Form", "Poly-G trimming"))
		self.label_8.setText(_translate("Form", "Log window"))
		self.recodingFileEntry.setText(_translate("Form", ""))
		self.bowtieIndexEntry.setText(_translate("Form", ""))
		self.humanReadsRemovalCheckbox.setText(_translate("Form", "Host reads removal"))
		self.adaptersTrimmingCheckbox.setText(_translate("Form", "Adapters trimming"))
		self.sampleNameRecodingCheckbox.setText(_translate("Form", "Sample file name recoding"))
		self.readsDeduplicationCheckbox.setText(_translate("Form", "Reads deduplication"))
		self.merlinReferenceAlignmentCheckbox.setText(_translate("Form", "Merlin reference alignment"))
		self.label_9.setText(_translate("Form", "Tasks to perform"))
		self.outputFolderButton.setText(_translate("Form", "Open folder"))
		self.recodingButton.setText(_translate("Form", "Open file"))
		self.bowtieIndexButton.setText(_translate("Form", "Open file"))
		self.runButton.setText(_translate("Form", "Run"))
		self.numThreadsCombo.setItemText(0, _translate("Form", "1"))
		self.numThreadsCombo.setItemText(1, _translate("Form", "2"))
		self.numThreadsCombo.setItemText(2, _translate("Form", "3"))
		self.numThreadsCombo.setItemText(3, _translate("Form", "4"))
		self.numThreadsCombo.setItemText(4, _translate("Form", "5"))
		self.numThreadsCombo.setItemText(5, _translate("Form", "6"))
		self.numThreadsCombo.setItemText(6, _translate("Form", "7"))
		self.numThreadsCombo.setItemText(7, _translate("Form", "8"))
		self.numThreadsCombo.setItemText(8, _translate("Form", "9"))
		self.numThreadsCombo.setItemText(9, _translate("Form", "10"))
		self.numThreadsCombo.setItemText(10, _translate("Form", "11"))
		self.numThreadsCombo.setItemText(11, _translate("Form", "12"))
		self.numThreadsCombo.setItemText(12, _translate("Form", "13"))
		self.numThreadsCombo.setItemText(13, _translate("Form", "14"))
		self.numThreadsCombo.setItemText(14, _translate("Form", "15"))
		self.numThreadsCombo.setItemText(15, _translate("Form", "16"))
		self.numThreadsCombo.setItemText(16, _translate("Form", "17"))
		self.numThreadsCombo.setItemText(17, _translate("Form", "18"))
		self.numThreadsCombo.setItemText(18, _translate("Form", "19"))
		self.numThreadsCombo.setItemText(19, _translate("Form", "20"))
		self.numThreadsCombo.setItemText(20, _translate("Form", "21"))
		self.numThreadsCombo.setItemText(21, _translate("Form", "22"))
		self.numThreadsCombo.setItemText(22, _translate("Form", "23"))
		self.numThreadsCombo.setItemText(23, _translate("Form", "24"))
		self.selectFilesButton.setText(_translate("Form", "Select files"))
		self.label.setText(_translate("Form", "Fastq files"))


if __name__ == "__main__":
	import sys
	import signal
	# Ctrl-C in the terminal ends GRACy even mid-batch, when the window refuses to close (#138).
	signal.signal(signal.SIGINT, signal.SIG_DFL)
	uiscale.apply_qt_scaling()   # before the QApplication: Qt reads it at start-up (#108)
	app = QtWidgets.QApplication(sys.argv)
	Form = QtWidgets.QWidget()
	installationDirectory = sys.argv[1]
	ui = Ui_Form()
	ui.setupUi(Form,installationDirectory)
	Form.show()
	sys.exit(app.exec_())

