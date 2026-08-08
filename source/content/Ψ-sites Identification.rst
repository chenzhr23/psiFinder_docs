Ψ-sites Identification
=======================

.. role:: red

.. contents::
    :local:

psiFinder ``Ψ-sites Identification`` was developed with a core C program--``psiFinder`` (as the core of psiFinder package), for seeking the reverse transcriptase stop sites (RTS) and output the overall RTS information.

.. image:: /images/identification.png
   :align: center

To build rRNA datasets for overall Ψ identification, we first download files from three databases: Modomics, snOPY, and snoRNABase. Since human 5.8s rRNA (chr21:8212571-8212727), 18s rRNA (chr21:8209631-8211499), and 28s rRNA (chr21:8213888-8218941) have multiple copies in the genome, we extracted one of the copies for subsequent analyses. We calculate and gain the relative position of Ψ sites on each rRNA. Centering on these sites and extending 10 nt of upstream and downstream, we then extract 21 nt sequences in bulk and map them to human genome (-v 0 -a -m 1000 --best --strata) using bowtie. A total of 96 Ψ sites were obtained in the above copy and used as a positive subset of the dataset to perform ROC evaluation or SVM modeling. Meanwhile, using bedtools (v2.30.0) intersect tools (-v -s), the sites that were identified as not Ψ sites were extracted from the above copy and used as a negative subset of the dataset.

.. image:: /images/identification_psiFinder_workflow.png
   :align: center

Input
---------

Users should choose to upload files in bam format for both CMC-input and CMC-treated groups. Upload reference genome file in fasta format and set the output path of directory. Input the file name for the output information (i.e. file name with ``.bed`` suffix).

To set the output path of directory, users can right click in the pop up file chooser (click ``browse``) of ``Out file dir<path>``


Option
---------
Multiple option are provided for psiFinder argument control.

customize psiFinder argument
************************************
if your want to customize the psiFinder argument, do not check :red:`get all psi information` or check :red:`plot ROC` option.

get all psi information
*************************
If this option is checked, ``Detail`` argument input will be blocked and psiFinder will generate only the overall psi information file.

plot ROC
*************************
If this option is checked, ``Detail`` argument input will be blocked and psiFinder will run ROC analysis on overall psi information.

search psi sites
********************
Correspond to psiFinder ``-U/--psi`` argument.

skip read with soft clip
*************************
Default is false, correspond to psiFinder ``-S/--soft`` argument.

normalized reads to the locus number
********************************************
Correspond to psiFinder ``-n/--norm`` argument.

keep duplication
*************************
Default is false, correspond to psiFinder ``-c/--collapser`` argument.

Identify Ψ-sites using different approaches
---------------------------------------------

(1) SVM: Support Vector Machine
****************************************
If ``SVM`` QT wideget is clicked and popouped:

-  press ``BUILD`` button will run ``svm.sh`` and ``svm_build_totalRNA.r`` to generate file with ``_SVM_model.RData`` suffix, which is the support vector model built by SVM algorithm.
-  press ``PREDICT`` button will run ``svm_predict_totalRNA.sh`` and ``svm_predict_totalRNA.r`` to generate file with ``_svm_psi_prediction.bed`` suffix, which is the candidate Ψ-sites predicted by SVM algorithm.

.. image:: /images/SVM.png
   :align: center

.. note:: All user input will be recorded in a plain text file with suffixes ``_svm_totalRNA_build.txt`` and ``_svm_totalRNA_predict.txt`` in psiFinder/config and help users to easily reload the previous config (by simply clicking ``CONFIG`` button).

(2) ANN: Artificial Neural Network
*****************************************
If ``ANN`` QT wideget is clicked and popouped:

-  press ``Build`` button will run ``ann.sh`` and ``ann_build_totalRNA.r`` to generate file with ``_ANN_model.RData`` suffix, which is the artifical neuralnet model (resilient backpropagation with weight backtracking, two layers, each 12 neuron).
-  press ``PREDICT`` button will run ``ann_predict_totalRNA.sh`` and ``ann_predict_totalRNA.r`` to generate file with ``_ann_psi_prediction.bed`` suffix, which is the candidate Ψ-sites predicted by ANN algorithm.

.. image:: /images/ANN.png
   :align: center


.. note:: All user input will be recorded in a plain text file with suffixes ``_ann_totalRNA_build.txt`` and ``_ann_totalRNA_predict.txt`` in psiFinder/config and help users to easily reload the previous config (by simply clicking ``CONFIG`` button).

(3) ROC: Receiver Operating Characteristic
*************************************************
If ``plot ROC`` option is checked,  ``3.1_psiFinder_roc.sh`` will run ``roc.r`` to generate file with ``_roc_psi_prediction.bed`` suffix, which is the candidate Ψ-sites gained by ROC best threshold (determined by one of the six variables with the highest F1 score).


(4) User-defined: Customize key thresholds
********************************************
By user-defined thresholds with stringent statistical controls, psiFinder allows users to filter and preserve highly reliable true positive Ψ sites (expertise of threshold determination is needed).

.. image:: /images/User-defined.png
   :align: center


Schematic overview of the six key metrics:

.. image:: /images/principle.png
   :align: center

.. note:: All user input will be recorded in a plain text file with suffixes ``_user_defined_predict.txt`` in psiFinder/config and help users to easily reload the previous config (by simply clicking ``CONFIG`` button).
