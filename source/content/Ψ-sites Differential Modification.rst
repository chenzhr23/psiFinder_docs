Ψ-sites Differential Modification
===========================================

.. contents::
    :local:

psiFinder ``Ψ-sites Differential Modification`` utilize `limma <https://www.bioconductor.org/packages/devel/bioc/vignettes/limma/inst/doc/usersguide.pdf>`_ to generate result for Ψ-sites differential modification based on ``stopRatioFC`` of input psiFinder result files.

.. image:: /images/Differential_Modification.png
   :align: center

Input
------
Users should choose to upload files (i.e. psiFinder result with ``_all.bed`` suffix) to ``pseUdiff`` QT widget in bed format, , to construct Ψ-sites differential modification comparison.

.. note:: **Group1**: normally the control group, input required at least two samples; **Group2**: normally the experiment group , input required at least two samples.

Option
----------------------

up-log2FC
********************
Users can customize the up-regulated fold change threshold by setting ``up-log2FC``, for example, if ``up-log2FC`` is set as ``1.00``, then result with log2(fold change) > 1.00 is retained.

down-log2FC
**********************
Users can customize the down-regulated fold change threshold by setting ``down-log2FC``, for example, if ``down-log2FC`` is set as ``-1.00``, then result with log2(fold change) < -1.00 is retained.


P.Value
********************
Users can customize the statistical test threshold by setting ``P.Value``, for example, if ``P.Value`` is set as ``0.05``, then result with p value < 0.05 is retained.

min-fold
**********************
Users can customize the minimum stopRatioFC threshold of each group by setting ``min-fold``, for example, if ``min-fold`` is set as ``2.00``, then result with minimum ``stopRatioFC > 2.00`` (each sample) is retained.

.. note:: All user input will be recorded in a plain text file with suffix ``_pseUdiff_config.txt`` in psiFinder/config and help users to easily reload the previous config (by simply clicking ``CONFIG`` button).
