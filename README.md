# Y-90 Partition Dose Calculator

A local Y-90 TARE partition-model dose calculator for independent calculation and validation.

This project is intended for personal research, education, workflow prototyping, and independent calculation checking. It is not a cleared clinical device.

## Features

The calculator supports a SIR-Spheres-style three-compartment partition calculation using:

- treated territory volume
- tumor volume
- tumor-to-normal liver perfusion ratio
- lung shunt fraction
- target tumor dose or prescribed activity
- liver density assumption
- lung mass assumption
- residual waste correction
- Y-90 decay correction from calibration time to treatment time
- rough right- and left-liver segmental volume reference tables

## Run

Open `app.html` in a browser, or on Windows double-click:

```text
launch_y90_dose_calculator.bat
```

## Test

```powershell
python -m unittest discover -s y90-dose-calculator
```

## Important

This project is for research, education, and independent calculation checking only. It is not a cleared clinical device and must be validated against manufacturer labeling, local medical physics review, institutional policy, and patient-specific clinical judgment before any clinical use.

## Reference

Mise Y, Satou S, Ishizawa T, et al. Three-dimensional volumetry in 107 normal livers reveals clinically relevant inter-segment variation in size. *HPB (Oxford).* 2014;16(5):439-447. Full text: https://pmc.ncbi.nlm.nih.gov/articles/PMC4008162/
