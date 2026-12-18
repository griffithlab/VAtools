VCF FACETS MAF Annotator
========================

The VCF FACETS MAF Annotator copies allele-specific FACETS annotations from a
mutation annotation format (MAF) file into the selected tumor's VCF FORMAT
fields.

Usage
-----

.. program-output:: vcf-facets-maf-annotator -h

Inputs and allele matching
--------------------------

Use a ``vcf2maf`` MAF that has been annotated with FACETS. The default mappings
use the columns produced by ``annotate-maf-wrapper.R`` in
``mskcc/facets-suite:2.0.9``. The MAF must include ``Chromosome``,
``Start_Position``, ``End_Position``, ``Reference_Allele``, ``Tumor_Seq_Allele2``,
``Tumor_Sample_Barcode``, ``vcf_pos``, and the mapped annotation columns. Both
input files can be gzip-compressed.

Use the original VCF or a downstream VCF that preserves its ``POS``, ``REF``, and
``ALT`` values. The tool matches each VCF ALT allele using the chromosome, the
original position in ``vcf_pos``, and the MAF start position and alleles. It
follows the allele trimming and indel coordinate rules of ``vcf2maf`` 1.6.22.

Use ``--tumor-sample-name`` to select a ``Tumor_Sample_Barcode`` when the MAF
contains multiple tumors. If the MAF contains one tumor, the tool selects it
automatically. The selected barcode must match a sample name in the VCF header.

Output FORMAT fields
--------------------

By default, the tool adds 22 FORMAT fields. Each field has ``Number=A``, which
means one value per alternate allele, in the order listed in ``ALT``. For
example, if ``ALT=A,T`` and only ``T`` has a CCF of 0.9, the selected tumor's
value for that field is ``.,0.9``. Other samples have missing values for newly
added fields.

* ``tcn`` and ``lcn`` contain total and minor-allele copy number.
* ``cf`` contains the cellular fraction of the copy-number segment.
* ``purity`` contains tumor purity.
* ``t_var_freq`` contains the observed tumor variant allele frequency.
* ``expected_alt_copies`` contains the expected number of mutant copies.
* ``ccf_Mcopies``, ``ccf_1copy``, and ``ccf_expected_copies`` contain
  cancer-cell fraction (CCF) estimates using the major-allele copy count, one
  mutant copy, and the expected mutant copy count, respectively. Each estimate
  has four companion fields with suffixes ``_lower``, ``_upper``, ``_prob95``,
  and ``_prob90``.
* ``clonality`` contains the mutation clonality classification.

By default, the output is written next to the input. For example,
``sample.vcf`` produces ``sample.facets.vcf`` and ``sample.vcf.gz`` produces
``sample.facets.vcf.gz``. Use ``--output-vcf`` to supply a different path.
The tool reports match counts to standard error. With
``--require-all-maf-matched``, it writes the output only if every MAF row for the
selected tumor matches a VCF allele.

Custom column mappings
----------------------

Use ``-m`` or ``--column-mappings`` to select columns or customize the output
field names. Separate mappings with commas. Each mapping uses this syntax.

.. code-block:: text

   source_col:format_field:type:description[:source[:version]]

Supported types are ``Integer``, ``Float``, ``Character``, and ``String``.

Updating existing annotations
-----------------------------

If an output FORMAT ID already exists, use ``--overwrite`` to reuse the
field. The existing field must have ``Number=A`` and the type specified by
the mapping. The tool replaces values supplied by the MAF and keeps existing
values for alleles without a new value. Add ``--clear-existing`` to clear the
selected tumor's values for the mapped fields on every record before applying
the new annotations. ``--clear-existing`` requires ``--overwrite``. Both
options preserve existing annotations for other samples.

Examples
--------

Annotate a tumor with the default fields and require each MAF row to match.

.. code-block:: bash

   vcf-facets-maf-annotator sample.vcf.gz tumor.ccf.maf \
      --tumor-sample-name TUMOR \
      --require-all-maf-matched \
      -o sample.facets.vcf.gz

Copy only the major-allele CCF estimate and write it to the ``FACETS_CCF``
FORMAT field.

.. code-block:: bash

   vcf-facets-maf-annotator sample.vcf.gz tumor.ccf.maf \
      -m "ccf_Mcopies:FACETS_CCF:Float:FACETS CCF using major-allele copies" \
      -o sample.ccf.vcf.gz
