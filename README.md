# hands-on-Gibbs-correction
This code presents a step-by-step calculation of the thermal correction to Gibbs free energy using molecular vibrational frequencies, following the statistical mechanics formalism as implemented in the Gaussian16 software package.
There has been some confusion among beginners regarding whether the famous Gaussian16 implicitly incorporates the zero-point energy (ZPE) contribution into the reported thermal correction to Gibbs free energy. In this code, I have explicitly extracted the vibrational frequencies and other thermochemical parameters from the Gaussian output and recalculated the thermal correction to Gibbs free
energy using the same statistical mechanical framework as employed by Gaussian. The results confirm that Gaussian16 does implicitly include the ZPE contribution in its thermal correction to Gibbs free energy. Therefore, when computing the final Gibbs free energy by adding the thermal correction to the electronic energy, there is no need to add ZPE separately; otherwise, the Gibbs free energy will be overestimated by exactly the amount of the zero-point contribution.

## Tutorial notebook: `Gibbs_correction_tutorial.ipynb`

A short notebook that rebuilds Gaussian 16's "Thermal correction to Gibbs Free Energy" (0.059336 Hartree for the example molecule) from the mass, moments of inertia, frequencies and spin multiplicity. One figure shows how the correction is built up, starting from the ZPE, which proves that the ZPE is already included. It replaces the original `gibbs.py` (still in the git history); `manual.pdf` gives the formulas.

Run it locally with `pip install -r requirements.txt` and `jupyter notebook`, or open it in Google Colab:
https://colab.research.google.com/github/philipsrai/hands-on-Gibbs-correction/blob/main/Gibbs_correction_tutorial.ipynb
