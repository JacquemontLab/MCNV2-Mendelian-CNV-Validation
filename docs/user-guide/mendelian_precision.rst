Mendelian Precision
===================

Mendelian Precision (MP) is the core quality metric in MCNV2. It is the proportion of offspring CNV calls that are inherited from a parent in parent–offspring trios.

.. note::

   Mendelian Precision is defined as:

   .. math::

      \text{MP} = \frac{I}{N} = 1 - \frac{E}{N}

   where:

   * **N** = Total number of CNVs detected in offspring
   * **I** = Number of inherited CNVs (found in at least one parent)
   * **E** = Number of non-inherited CNVs (not found in parents)

**Rationale:**

True *de novo* CNVs are rare, so most non-inherited CNVs are expected to be false positives. MP is therefore a proxy for CNV call precision based on Mendelian consistency. It is not a direct measure of precision, and it does not require an external reference callset.

Interpretation
--------------

MCNV2 does not use fixed MP categories. MP depends on the caller, the data type, the CNV type and size, and the cohort, including its rate of true *de novo* CNVs.

We recommend a data-driven approach instead:

* Examine MP together with the number of retained CNVs across quality thresholds.
* Choose a threshold near the onset of the MP plateau, where stricter filtering removes more CNVs with little gain in MP.
* Compare MP across filtering strategies within the same callset, rather than against a universal cut-off.

Transmission types
------------------

MCNV2 calculates MP using two complementary approaches:

1. **CNV-level matching** (coordinate-based) — Based on genomic coordinate overlap
2. **Gene-level matching** (gene-based) — Based on shared affected genes

.. seealso::

   See :doc:`inheritance` for detailed algorithms, advantages, and limitations
   of each approach.

**MP calculation:**

MP can be computed separately using each approach:

.. math::

   \text{MP}_{\text{CNV}} = \frac{\text{True (transmitted_cnv)}}{\text{Total CNVs}}

.. math::

   \text{MP}_{\text{gene}} = \frac{\text{True (transmitted_gene)}}{\text{Total CNV–gene pairs}}

At the gene level, each row is a CNV–gene pair. Intergenic CNVs cannot be classified and are not included.

**Why use both:**

* CNV-level works for all CNVs (including intergenic)
* Gene-level is robust to breakpoint variability (genic CNVs only)
* The two approaches provide complementary quality assessments

**Recommendation:**

Compute MP using both approaches. Differences between MP_CNV and MP_gene
reflect the interplay of breakpoint precision and CNV fragmentation in
your specific dataset.

MP stratification
-----------------

To identify quality issues and filtering strategies, MP should be computed across multiple dimensions:

By CNV size
~~~~~~~~~~~

**Size ranges:**

* 1-30 kb
* 30-50 kb
* 50-100 kb
* 100-200 kb
* 200-500 kb
* 500 kb-1 Mb
* >1 Mb

**Interpretation:**

MP often differs between size classes, but the pattern depends on the caller and the data type. For example, very small or very large CNVs can have lower MP in some callsets. Always examine MP by size before choosing size filters.

By CNV type
~~~~~~~~~~~

**DEL vs DUP:**

MP is calculated separately for deletions and duplications. Their MP can differ, and the direction of the difference depends on the callset.

By quality score
~~~~~~~~~~~~~~~~

**Quality metrics:**

MP can be stratified by various quality scores:

* **Score** — Caller-specific quality score
* **SNP** — Number of supporting SNPs (array data)
* **% Overlap** — Reciprocal overlap percentage between CNVs detected by multiple algorithms

**Typical pattern:**

MP often increases with quality score and may reach a plateau. A plateau can help identify a suitable filtering threshold.

**Example (illustrative values):**

* Score ≥10: MP = 65%
* Score ≥30: MP = 78%
* Score ≥50: MP = 90%
* Score ≥200: MP = 92% (plateau)

**Suggested threshold:** ≥50 (stricter filtering removes CNVs with little gain in MP)

Filtering strategies
--------------------

To increase MP while retaining biologically relevant CNVs, MCNV2 supports multiple filtering approaches:

CNV-level filters
~~~~~~~~~~~~~~~~~

**Size filters:**

* Minimum size (bp)
* Maximum size (bp)
* Target specific size ranges

**Quality score filters:**

* Minimum quality score
* Minimum number of supporting probes/reads
* Minimum caller concordance

.. important::

   **Highly recommended:** Apply problematic region filters to all datasets.

   CNVs in these regions are enriched for false positives due to:

   * Read mismapping (segmental duplications)
   * Poor mappability (centromeres, telomeres)
   * Genuine polymorphism (HLA region)

   Recommended threshold: Exclude CNVs with >50% overlap.

Gene-level filters
~~~~~~~~~~~~~~~~~~

**Exclusion lists:**

* Upload a list of genes to exclude (e.g., immunoglobulin genes, olfactory receptors)
* Useful for removing genes prone to technical artifacts

**Gene constraint filters (LOEUF):**

* Exclude CNVs affecting constrained genes (LOEUF < threshold)
* Rationale: CNVs in constrained genes may be true *de novo* events, which lower MP

.. important::

   **LOEUF filter for MP calculation only**

   MCNV2 can compute:

   * **MP excluding constrained genes**
   * **MP including all CNVs**

   CNVs affecting constrained genes may include true *de novo* events, which lower MP
   but are biologically real. Excluding them limits their potential contribution to MP.

   **Critical:** This exclusion is used for MP computation only. These CNVs are
   retained in the final dataset for downstream analyses.

See :doc:`filtering` for detailed filtering strategies.

Quality threshold selection
---------------------------

**Strategy:**

1. Plot MP and the number of retained CNVs across quality score thresholds.
2. Identify where MP begins to plateau.
3. Choose a threshold near the onset of the plateau, considering both MP and CNV retention.

**Example (illustrative values):**

.. code-block:: text

   For deletions 50-100kb:
   - Score ≥30  → MP = 75% (n = 500)
   - Score ≥50  → MP = 85% (n = 300)
   - Score ≥70  → MP = 92% (n = 150)  ← Plateau starts
   - Score ≥75  → MP = 92% (n = 140)  ← No further MP gain

   Suggested threshold: ≥70 (plateau reached, retains 150 CNVs)


Technical vs biological non-inheritance
---------------------------------------

Non-inherited CNVs include both:

1. **False-positive calls**, which lower MP and should be filtered.
2. **True *de novo* CNVs**, which also lower MP but are real and should be retained.

MP cannot distinguish these two groups. MCNV2 can limit the potential contribution of true *de novo* CNVs to MP by excluding CNVs that overlap constrained genes. The LOEUF cut-off is set by the user. In the MCNV2 paper, we used LOEUF < 0.6, following the gnomAD v4.0 recommendation. This filter does not identify all true *de novo* CNVs.

.. important::

   The LOEUF filter is used for MP computation only. CNVs overlapping constrained genes are retained in the final dataset for downstream analyses.

The effect of the LOEUF cut-off on MP can be checked directly. In the callset shown in Figure 1 of the MCNV2 paper (PennCNV and QuantiSNP calls from WGS-derived signals, 1,103 SPARK trios), overall MP remained stable across cut-offs from 0.35 to 1.0 (52.8–52.9% for deletions and 86.2–86.8% for duplications). The filter mainly increased MP for the few CNVs larger than 1 Mb (Supplementary Table S1 of the paper).


Global vs stratified MP
------------------------

**Global MP:**

* Single value for all CNVs (or all DEL, all DUP)
* Simple summary metric
* May mask quality issues in specific size ranges or quality bins

**Stratified MP:**

* MP computed for each size range and/or quality threshold
* Reveals patterns (e.g., size classes with low MP)
* Enables targeted filtering strategies

**Best practice:** Always examine stratified MP before applying filters.

.. admonition:: Use cases for Mendelian Precision

  **1. CNV caller evaluation**

  Compare MP across parameter settings or callsets generated from the same trios.

  **2. Quality control**

  Assess CNV call quality in a new dataset.

  **3. Filter optimization**

  Evaluate the impact of different filters on MP, to increase MP while retaining CNVs.

  **4. Method development**

  Use MP as an optimization criterion when developing new CNV calling methods.

  **5. Publication**

  Report MP, together with the filters used, as a callset-level quality summary based on Mendelian consistency.

Limitations
-----------

**Assumptions:**

* Parents are biological parents (not step-parents or adoption)
* Trio relationships are correctly specified in pedigree file
* True *de novo* CNVs are rare in the cohort; their rate can vary between cohorts

**Caveats:**

* MP is a proxy for CNV call precision based on Mendelian consistency, not a direct measure of precision
* MP does not distinguish between technical false positives and genuine *de novo* events
* MP is not a measure of sensitivity (cannot detect false negatives)
* MP depends on CNV detection in the parents as well as in the offspring. If true parental CNVs are missed, for example at low sequencing depth, inherited offspring CNVs are classified as non-inherited and MP decreases, even when the offspring calls are precise. In the GIAB trio, MP of Manta deletions decreased from 95.4% at ~30× to 84.4% at 15× and 64.5% at 5×, while benchmark precision stayed between 93.5% and 95.0% (Supplementary Table S5 of the paper). Interpret MP with caution in shallow-WGS callsets.

See also
--------

* :doc:`preprocessing` — How inheritance status is calculated
* :doc:`inheritance` — CNV-level vs gene-level matching in detail
* :doc:`filtering` — Filtering strategies to optimize MP
* :doc:`outputs` — Visualizations and tables