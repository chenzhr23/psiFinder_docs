Ψ-sites miRNA Target Prediction
==================================

.. contents::
    :local:

psiFinder ``Ψ-sites miRNA Target Prediction`` was developed for Ψ-sites miRNA target prediction (e.g. Ψ-modified mRNA regulated by miRNA).

.. image:: /images/MIscan.png
   :align: center

Input
------
Users should choose to upload files (i.e. rtsSeeker result) in bed format, miRNA sequence fasta file, and genome fasta file, to predict miRNA-(Ψ)target interaction.

miranda core algorithm parameters
*****************************************
``score/energy/scaling/strict`` options of miranda correspond to ``Set score threshold``, ``Set energy threshold``, ``Set scaling parameter``, and ``Demand strict 5' seed pairing``.

.. note:: All user input will be recorded in a plain text file with suffix ``_MIscan_config.txt`` in psiFinder/config and help users to easily reload the previous config (by simply clicking ``CONFIG`` button).
