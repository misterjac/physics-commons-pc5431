# PC-5431 · Can the measured electron–photon links herald entangled electrons?

For two independent copies of the published mean state of Henke et al., **no joint measurement on the photon polarizations** can herald entangled electron paths. The original electron–photon link is entangled. A singlet projection decides whether *any* joint herald can work for identical two-qubit links. For the reported mean it gives a positive conditional electron partial-transpose minimum of 0.02281208. In the published reconstruction chain 129 of 900,000 retained entries permit a swap. This is a calculation on measured source data. The proposed two-electron experiment still requires actual optical heralds and complementary electron measurements. [Paper](https://doi.org/10.1038/s41567-026-03508-9) · [Original data](https://doi.org/10.5281/zenodo.22145272)

In an explicit source-improvement model, replacing more than 18.326449% of each mean link by the aligned ideal Bell state suffices for a perfect analyzer. At 30% replacement the photon overlap must exceed roughly 92.5503% for the balanced beamsplitter coincidence analyzer. Only a fixed common two-qubit source is assumed in the impossibility statement. A new resolved source ensemble can have different properties.

## Reproduction

1. Run `python3 -I -B verify.py` using ordinary Python 3 to verify signs, root counts and thresholds for the rounded mean.
2. Run `python3 -B independent.py` with NumPy and SciPy installed for four-qubit contractions, an independent normal-form check and random-state comparisons.
3. For the posterior reanalysis, download `Dataset_Henke_Entanglement.zip` from the linked Zenodo record. Install NumPy, SciPy and h5py and run `python3 -B archive.py Dataset_Henke_Entanglement.zip`. The program checks the archive's published MD5, uses about 1.7 GB of temporary space for its HDF5 member, and reproduces the saved summary. The full raw archive is distributed by its authors.

The compact [mean matrix](mean.json) is adapted from Figure 4 by Jan-Wilke Henke, Hao Jeng, Murat Sivis and Claus Ropers under CC BY 4.0. It is Hermitized, rounded to 14 decimal places and accompanied by the original member name and hash. [Dataset and attribution](https://doi.org/10.5281/zenodo.22145272) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

[Proof and experimental witness](proof.md) · [Audit](audit.md) · [Work log](log.md) · [Integer certificates](check_output.txt) · [Independent results](independent_output.txt) · [Posterior reanalysis](archive_output.txt) · [Tool trace](trace/tools.json)
