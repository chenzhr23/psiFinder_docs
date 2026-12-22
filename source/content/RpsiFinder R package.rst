RpsiFinder R package
======================

Besides the graphical interface, the psiFinder toolkit is also available as an R
package named ``RpsiFinder``. It is an R API over the same C programs used by the
desktop application -- ``psiFinder``, ``psiAnnotator`` and ``psiACAscan`` (a few
functions also call ``bedtools``) -- and adds extra utilities for
pseudouridylation identification, so a whole analysis can be scripted and kept
reproducible inside an R session.

Source repository: `chenzhr23/RpsiFinder <https://github.com/chenzhr23/RpsiFinder>`_

.. note:: RpsiFinder is installed separately. The desktop analysis modes, online retry controls and Snakemake run directories in this guide apply to the Linux application. Check the R package documentation for its own options.

.. contents::
    :local:

Pre-installation
------------------

``psiFinder``, ``psiAnnotator`` and ``psiACAscan`` are C programs and are
predominantly used on Unix-based operating systems. For the usability of
RpsiFinder we therefore recommend installing the package on a Unix-based system,
or on Windows through WSL2.

.. tip:: A step-by-step WSL2 installation guide is available at
   `pureinfotech <https://pureinfotech.com/install-windows-subsystem-linux-2-windows-10/>`_.

The compiled helper programs are shipped inside the package under
``inst/program/``, so no separate download of the C tools is required.

The package also ships a small demo dataset (RT stop information from an ePSI-seq
total RNA sample), which is loaded by ``RpsiFinder_example()`` and needs no
download at all.

Installation
--------------

.. code:: r

    # use pacman to install packages in batch
    install.packages("pacman")
    library(pacman)

    # load and install required R packages
    p_load('remotes','dplyr','data.table','pROC','ggplot2','cowplot','gridExtra',
           'reshape2','stringr','RColorBrewer','scales','e1071','openxlsx',
           'caTools','ggpol','neuralnet','NeuralNetTools','tidyr')

    # install from github
    library("remotes")  # or run library("devtools")
    install_github("chenzhr23/RpsiFinder")

Function reference
--------------------

Every function writes its result into ``output_dir`` using ``output_name`` as the
file name prefix, which makes the intermediate files easy to chain together.

.. list-table::
   :header-rows: 1
   :widths: 26 74

   * - Function
     - Purpose
   * - ``RpsiFinder()``
     - R API for ``psiFinder``; calculates the overall reverse transcription stop information
   * - ``RpsiFinder_example()``
     - loads the bundled demo RT stop dataset into the global environment
   * - ``prefilt()``
     - keeps the desired chromosomes and base, and sites above a read-count threshold
   * - ``udfilt()``
     - keeps sites whose six identification metrics exceed user-defined thresholds
   * - ``ground_truth()``
     - prepares the known rRNA positive/negative Ψ-site ground truth dataset
   * - ``user_defined()``
     - evaluates user-defined thresholds against the ground truth dataset
   * - ``psiROC()``
     - performs ROC evaluation and derives the best threshold
   * - ``psiSVM()`` / ``psiSVMpred()``
     - builds an SVM model, then predicts Ψ-sites with it
   * - ``psiANN()`` / ``psiANNpred()``
     - builds an ANN model, then predicts Ψ-sites with it
   * - ``RpsiAnnotator()``
     - R API for ``psiAnnotator``; annotates a prediction result
   * - ``mod_info()``
     - prepares the modification information dataset required by ``RpsiACAscan()``
   * - ``RpsiACAscan()``
     - R API for ``psiACAscan``; generates H/ACA snoRNA-RNA interaction information
   * - ``tidy_psiACAscan()``
     - organizes the ``psiACAscan`` result into a tidy data table
   * - ``plot_psi_pos()``
     - draws the Ψ position onto an SVG secondary-structure diagram

Usage
-------

Ψ-site identification
^^^^^^^^^^^^^^^^^^^^^^^

Calculate overall reverse transcription stop information
""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

``RpsiFinder()`` generates the overall RT site information with the default
options ``-p 1.5 -t 5 -r 0.05 -M 1 -f 1 -m 0 -s -w 20``. ``gene_bed12`` is a
bed12 annotation file, usually downloaded from databases such as UCSC or ENSEMBL,
or assembled with the usual bioinformatics tools.

The result is written to ``output_dir/output_name.txt``, and when the call
finishes a variable named after ``output_name`` is assigned in the global
environment, holding the RT stop information derived from the
CMC-treated/CMC-input pair.

.. code:: r

    library("RpsiFinder")
    RpsiFinder(genome_fa="../test_data/genome/hg38.fa",
               genome_fai="../test_data/genome/hg38.fa.fai",
               treat_bam="../test_data/A2.cutadapt.extendedFrags.collapse.cutBarcodes.fa.gzAligned.sortedByCoord.out.bam",
               input_bam="../test_data/A1.cutadapt.extendedFrags.collapse.cutBarcodes.fa.gzAligned.sortedByCoord.out.bam",
               gene_bed12="../test_data/annotation/hg38.gencode.v30.tRNA.refseqNcRNA.geneAnno.bed12",
               output_dir="../test_out/RpsiFinder_out",
               output_name="RpsiFinder_out")

    # or load the demo data deposited in the package
    RpsiFinder_example()

After ``RpsiFinder_example()`` finishes, the global environment contains a data
object named ``RpsiFinder_example``, loaded from ``ePSI-seq_test.txt``.

Pre-filt overall reverse transcription stop information
"""""""""""""""""""""""""""""""""""""""""""""""""""""""""

Sites with a low RT stop read abundance are removed to avoid false positives
caused by a very small number of RT reads (``treatStopNum > 10``), and only
called sites on a U base are retained, so that the enrichment reflects Ψ-CMC
rather than G-CMC or others.

.. code:: r

    prefilt_out <- prefilt(RpsiFinder_res=RpsiFinder_example,
                           target_chrom="^chr[0-9|a-z|A-Z]*$",
                           target_base="T",
                           treatStopNum_thres=10,
                           output_dir="../test_out/RpsiFinder_out",
                           output_name="test_prefilt")

Once the pre-filt result is available, choose one of three approaches to perform
Ψ-site identification: User-defined, SVM or ANN.

a) User-defined
""""""""""""""""""

``udfilt()`` retains the sites whose identification metrics are greater than the
given thresholds: ``treatPreRpmFold``, ``treatAfterRpmFold``, ``treatStopRatio``,
``preRpmFoldRatio``, ``afterRpmFoldRatio`` and ``stopRatioFC``.

.. code:: r

    RpsiFinder_example()

    prefilt_out <- prefilt(RpsiFinder_res=RpsiFinder_example,
                           target_chrom="^chr[0-9|a-z|A-Z]*$",
                           target_base="T",
                           treatStopNum_thres=10,
                           output_dir="../test_out/RpsiFinder_out",
                           output_name="test_prefilt")

    udfilt_out <- udfilt(RpsiFinder_res_file="../test_out/RpsiFinder_out/test_prefilt.txt",
                         treatPreRpmFold_thres=1.5,
                         treatAfterRpmFold_thres=1.5,
                         treatStopRatio_thres=0.04,
                         preRpmFoldRatio_thres=1.5,
                         afterRpmFoldRatio_thres=1.5,
                         stopRatioFC_thres=1.5,
                         output_dir="../test_out/RpsiFinder_out",
                         output_name="test_udfilt")

    # prepare the ground truth data set (known rRNA positive/negative sites)
    ground_truth(RpsiFinder_res_file="../test_out/RpsiFinder_out/test_udfilt.txt",
                 known_rRNA_bed="../test_data/ground_truth/hg38_human_chr21_rRNA_known_pseudoU_SingleSites.bed",
                 rrna_chr21_bed="../test_data/ground_truth/rrna_chr21.bed",
                 output_dir="../test_out/ground_truth",
                 output_name="ground_truth")

    # evaluate the user-defined thresholds on the ground truth rRNA data set
    user_defined(rocfile="../test_out/ground_truth/ground_truth_roc_plot.txt",
                 rRNAfile="../test_data/ground_truth/hg38_human_chr21_rRNA_known_pseudoU_SingleSites.bed",
                 filtfile="../test_out/RpsiFinder_out/test_udfilt.txt",
                 output_dir="../test_out/user_defined",
                 output_name="user_defined")

b) SVM
"""""""""

.. code:: r

    RpsiFinder_example()

    prefilt_out <- prefilt(RpsiFinder_res=RpsiFinder_example,
                           target_chrom="^chr[0-9|a-z|A-Z]*$",
                           target_base="T",
                           treatStopNum_thres=10,
                           output_dir="../test_out/RpsiFinder_out",
                           output_name="test_prefilt")

    ground_truth(RpsiFinder_res_file="../test_out/RpsiFinder_out/test_prefilt.txt",
                 known_rRNA_bed="../test_data/ground_truth/hg38_human_chr21_rRNA_known_pseudoU_SingleSites.bed",
                 rrna_chr21_bed="../test_data/ground_truth/rrna_chr21.bed",
                 output_dir="../test_out/ground_truth",
                 output_name="ground_truth")

    # ROC evaluation based on the ground truth data set
    psiROC(rocfile="../test_out/ground_truth/ground_truth_roc_plot.txt",
           rRNAfile="../test_data/ground_truth/hg38_human_chr21_rRNA_known_pseudoU_SingleSites.bed",
           rRNAfile2="../test_data/ground_truth/hg38.psiU.SingleSites.bed",
           filtfile="../test_out/RpsiFinder_out/test_prefilt.txt",
           output_dir="../test_out/roc",
           output_name="roc")

    # build the SVM model
    psiSVM(rocfile="../test_out/ground_truth/ground_truth_roc_plot.txt",
           rRNAfile="../test_data/ground_truth/hg38_human_chr21_rRNA_known_pseudoU_SingleSites.bed",
           rRNAfile2="../test_data/ground_truth/hg38.psiU.SingleSites.bed",
           filtfile="../test_out/RpsiFinder_out/test_prefilt.txt",
           output_dir="../test_out/svm_model",
           output_name="svm_model")

    # predict sites with the SVM model
    psiSVMpred(filtfile="../test_out/RpsiFinder_out/test_prefilt.txt",
               svmmodelfile="../test_out/svm_model/svm_model_SVM_model.RData",
               rRNAfile="../test_data/ground_truth/hg38_human_chr21_rRNA_known_pseudoU_SingleSites.bed",
               output_dir="../test_out/svm_predict",
               output_name="svm_predict")

c) ANN
"""""""""

.. code:: r

    RpsiFinder_example()

    prefilt_out <- prefilt(RpsiFinder_res=RpsiFinder_example,
                           target_chrom="^chr[0-9|a-z|A-Z]*$",
                           target_base="T",
                           treatStopNum_thres=10,
                           output_dir="../test_out/RpsiFinder_out",
                           output_name="test_prefilt")

    ground_truth(RpsiFinder_res_file="../test_out/RpsiFinder_out/test_prefilt.txt",
                 known_rRNA_bed="../test_data/ground_truth/hg38_human_chr21_rRNA_known_pseudoU_SingleSites.bed",
                 rrna_chr21_bed="../test_data/ground_truth/rrna_chr21.bed",
                 output_dir="../test_out/ground_truth",
                 output_name="ground_truth")

    # ROC evaluation based on the ground truth data set
    psiROC(rocfile="../test_out/ground_truth/ground_truth_roc_plot.txt",
           rRNAfile="../test_data/ground_truth/hg38_human_chr21_rRNA_known_pseudoU_SingleSites.bed",
           rRNAfile2="../test_data/ground_truth/hg38.psiU.SingleSites.bed",
           filtfile="../test_out/RpsiFinder_out/test_prefilt.txt",
           output_dir="../test_out/roc",
           output_name="roc")

    # build the ANN model
    psiANN(rocfile="../test_out/ground_truth/ground_truth_roc_plot.txt",
           rRNAfile="../test_data/ground_truth/hg38_human_chr21_rRNA_known_pseudoU_SingleSites.bed",
           rRNAfile2="../test_data/ground_truth/hg38.psiU.SingleSites.bed",
           filtfile="../test_out/RpsiFinder_out/test_prefilt.txt",
           output_dir="../test_out/ann_model",
           output_name="ann_model")

    # predict sites with the ANN model
    psiANNpred(filtfile="../test_out/RpsiFinder_out/test_prefilt.txt",
               annmodelfile="../test_out/ann_model/ann_model_ANN_model.RData",
               rRNAfile="../test_data/ground_truth/hg38_human_chr21_rRNA_known_pseudoU_SingleSites.bed",
               output_dir="../test_out/ann_predict",
               output_name="ann_predict")

.. note:: The three approaches mirror the ``Mode options`` of the graphical
   interface, so a scripted run and a run driven from the window are directly
   comparable. See :doc:`Ψ-sites Identification` for the meaning of the metrics
   and of the SVM/ANN models.

Ψ-site annotation
^^^^^^^^^^^^^^^^^^^

``RpsiAnnotator()`` annotates any of the prediction results produced above; only
the input file and the output directory change.

.. code:: r

    # annotate the prediction result generated by the ROC best threshold
    RpsiAnnotator(input_bedfile="../test_out/roc/roc_roc_psi_prediction.bed",
                  annotation_bed6file="../test_data/annotation/hg38.genecode.v30.tRNA.snoRNA.miRNA.rmsk.exonFeatures.bed6",
                  output_dir="../test_out/roc_annotation",
                  output_name="roc_annotation")

    # annotate the result generated by user-defined thresholds
    RpsiAnnotator(input_bedfile="../test_out/RpsiFinder_out/test_udfilt.bed",
                  annotation_bed6file="../test_data/annotation/hg38.genecode.v30.tRNA.snoRNA.miRNA.rmsk.exonFeatures.bed6",
                  output_dir="../test_out/ud_annotation",
                  output_name="ud_annotation")

    # annotate the SVM prediction result
    RpsiAnnotator(input_bedfile="../test_out/svm_predict/svm_predict_svm_psi_prediction.bed",
                  annotation_bed6file="../test_data/annotation/hg38.genecode.v30.tRNA.snoRNA.miRNA.rmsk.exonFeatures.bed6",
                  output_dir="../test_out/svm_annotation",
                  output_name="svm_annotation")

    # annotate the ANN prediction result
    RpsiAnnotator(input_bedfile="../test_out/ann_predict/ann_predict_ann_psi_prediction.bed",
                  annotation_bed6file="../test_data/annotation/hg38.genecode.v30.tRNA.snoRNA.miRNA.rmsk.exonFeatures.bed6",
                  output_dir="../test_out/ann_annotation",
                  output_name="ann_annotation")

Ψ-site target prediction
^^^^^^^^^^^^^^^^^^^^^^^^^^

To run ``RpsiACAscan()``, the modification information dataset has to be prepared
first. ``pred_method`` records which identification approach the input came from.

.. code:: r

    mod_info(RpsiFinder_res_file="../test_out/roc/roc_roc_psi_prediction.bed",
             RpsiAnnotator_res_file="../test_out/roc_annotation/roc_annotation_anno.bed",
             psiU.SingleSites.bed="../test_data/ground_truth/hg38.psiU.SingleSites.bed",
             pred_method="roc",
             output_dir="../test_out/mod_info",
             output_name="mod_info")

    mod_info(RpsiFinder_res_file="../test_out/user_defined/user_defined_ud_psi_prediction.bed",
             RpsiAnnotator_res_file="../test_out/ud_annotation/ud_annotation_anno.bed",
             psiU.SingleSites.bed="../test_data/ground_truth/hg38.psiU.SingleSites.bed",
             pred_method="user-defined",
             output_dir="../test_out/mod_info",
             output_name="mod_info")

    mod_info(RpsiFinder_res_file="../test_out/svm_predict/svm_predict_svm_psi_prediction.bed",
             RpsiAnnotator_res_file="../test_out/svm_annotation/svm_annotation_anno.bed",
             psiU.SingleSites.bed="../test_data/ground_truth/hg38.psiU.SingleSites.bed",
             pred_method="svm",
             output_dir="../test_out/mod_info",
             output_name="mod_info")

    mod_info(RpsiFinder_res_file="../test_out/ann_predict/ann_predict_ann_psi_prediction.bed",
             RpsiAnnotator_res_file="../test_out/ann_annotation/ann_annotation_anno.bed",
             psiU.SingleSites.bed="../test_data/ground_truth/hg38.psiU.SingleSites.bed",
             pred_method="ann",
             output_dir="../test_out/mod_info",
             output_name="mod_info")

Then run ``psiACAscan`` to generate the H/ACA snoRNA-RNA interaction information,
and tidy the raw output into a data table.

.. code:: r

    # H/ACA snoRNA-RNA interaction information for the ANN prediction result
    RpsiACAscan(acaboxseq="../test_data/annotation/human_hg38_snoRNABase_snoDB_rmRepeat.collapse.fa",
                modifiedfile="../test_out/mod_info/ann_predict_ann_psi_prediction_modinfo.txt",
                output_dir="../test_out/RpsiACAscan_out",
                output_name="RpsiACAscan_out")

    # organize the psiACAscan result into a tidy data table
    tidy_psiACAscan(infile="../test_out/RpsiACAscan_out/RpsiACAscan_out.txt",
                    appendfile="../test_out/mod_info/ann_annotation_anno.bed6.append",
                    orphaninfoFile="../test_data/annotation/human_hg38_snoRNABase_snoDB_rmRepeat_addorphaninfo.csv",
                    psiU.SingleSites.bed="../test_data/ground_truth/hg38.psiU.SingleSites.bed",
                    output_dir="../test_out/tidy_psiACAscan_out",
                    output_name="tidy_psiACAscan_out")

.. seealso:: :doc:`Ψ-sites snoRNA Target Prediction` and
   :doc:`Ψ-sites and snoRNA Interaction` describe the same analyses as performed
   from the graphical interface.
