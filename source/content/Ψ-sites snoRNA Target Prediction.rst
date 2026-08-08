Ψ-sites snoRNA Target Prediction
===========================================

.. contents::
    :local:

psiFinder ``Ψ-sites snoRNA Target Prediction`` was developed with a core C program--``psiACAscan``, for Ψ-sites snoRNA target prediction.

.. image:: /images/snoRNA_target_prediction.png
   :align: center

Input
------
Users should choose to upload files (i.e. psiFinder result) in bed format, corresponding annotation file of the bed file (with `_anno.bed` sufffix), and snoRNA dataset ``human_hg38_snoRNABase_snoDB_rmRepeat.fa``, to predict snoRNA-(Ψ)target interaction.

.. note:: All user input will be recorded in a plain text file with suffix ``_psiACAscan_config.txt`` in psiFinder/config and help users to easily reload the previous config (by simply clicking ``CONFIG`` button).
