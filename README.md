# Fisher information-based optimal input locations for modal identification

Code for the paper published in *Journal of Sound and Vibration* (2019).
**DOI:** [https://doi.org/10.1016/j.jsv.2019.06.040](https://doi.org/10.1016/j.jsv.2019.06.040)

> ## 📌 Please cite this work
> **If you use this code, in whole or in part, please cite the paper below.**
> Citing it is how the authors get credit for making the code freely available.
>
> Jana, D., Mukhopadhyay, S., & Ray-Chaudhuri, S. (2019). Fisher information-based optimal input locations for modal identification. *Journal of Sound and Vibration*, 459, 114833. https://doi.org/10.1016/j.jsv.2019.06.040

```bibtex
@article{jana2019fisher,
  title   = {Fisher information-based optimal input locations for modal identification},
  author  = {Jana, Debasish and Mukhopadhyay, Suparno and Ray-Chaudhuri, Samit},
  journal = {Journal of Sound and Vibration},
  volume  = {459},
  pages   = {114833},
  year    = {2019},
  doi     = {10.1016/j.jsv.2019.06.040}
}
```

GitHub's **"Cite this repository"** button (right sidebar) gives the same citation in APA and BibTeX formats.

## Overview

Choosing **where to apply the input forces** in experimental modal analysis so that the measured responses carry the most information about the unknown modal parameters:

- optimal input locations maximize the trace of the **Fisher information matrix (FIM)**, with analytical derivatives obtained by writing accelerations in terms of pseudo-modal responses and a dimensionless scaling across parameter types;
- an explicit relation between the FIM and the mode-shape components at the input locations is derived;
- numerical studies cover single and multiple inputs and single and multiple modes, with modal parameters identified by the eigensystem realization algorithm (ERA) from noisy responses.

## Repository structure

| Folder | What it contains |
|---|---|
| `1_fisher_information_input_locations/` | Shear-building and truss models, modal derivatives, Fisher information for single and multiple inputs, and noise effects |
| `2_era_identification_single_input/` | ERA-based modal identification with noisy responses for a single input (revision, 2018) |
| `3_era_identification_multiple_inputs/` | The same for multiple inputs (revision, 2018) |

All code is MATLAB.

## Requirements

- MATLAB (Symbolic Math Toolbox for `SynbolicMath.m`)

## Data

No measured data are needed for the numerical studies; responses are simulated by the scripts.

The measured laboratory truss data (raw acceleration records, processed results and a sketch of the setup) are archived on Zenodo:

> **Dataset DOI: [10.5281/zenodo.25267731](https://doi.org/10.5281/zenodo.25267731)**

If you use the data, please cite both the paper and the dataset.

## Third-party code

- `optrealms.m` converts complex mode shapes to their most-real form. It is a 25-line utility signed only "HL, 2010" whose source we could not trace, so it is not redistributed here. The ERA identification scripts call it; please contact the authors for a copy.

## Notes

This is research code released as it was used for the paper. It has been organized, but not rewritten.

- In `3_era_identification_multiple_inputs/`, the line that saves `MultAct_InputForce.mat` (the randomly generated input forces) is commented out; uncomment it on the first run so later runs reuse the same forces.

### Not included
- `NoiseFisherInc.m`, an early trial of the noise study, superseded by `Shear_Modal_Fisher_SingleAct_Noise.m`.
- The paper's damage-localization example and the analysis of the laboratory truss experiment. The damage-locating-vector scripts are in the companion EURODYN 2017 repository (`optimal-input-location-modal-identification-eurodyn2017`); the experimental data are on Zenodo ([10.5281/zenodo.25267731](https://doi.org/10.5281/zenodo.25267731)).

## License

Released under the [MIT License](LICENSE). **If you use this code, please cite the paper above.**

## Contact

Debasish Jana: debasish.jana@colostate.edu
