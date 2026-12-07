# Repository of the Direct-indirect band gap in 1D solids

Repository of the project which will study the direct-indirect band gap transitions in 1D crystals.

## Folder organization

This repository is organized as follows:
- '1_Benchmarks/': contains scripts and data for benchmark calculations of simple atomic and molecular systems.
- '2_Crystals1D/': contains scripts and data for the direct-indirect band gap study of 1D crystals.


## (Updated) timeline of the project

Initially we were not planning on delving so deeply into the benchmark calculations. As we decided to go down that path, below is the updated timeline of the project.
 
```mermaid
gantt
    title Project timeline
    dateFormat  DD-MM-YYYY
    section Learning
    L1 - Quantum physics basics       :done, 01-11-2023, 60d
    L2 - Python basics                :done, 01-12-2023, 60d
    L3 - Electronic structure basics  :done, 01-01-2024, 45d
    L4 - HPC basics                   :active, 15-03-2024, 30d
    L5 - Machine learning basics      :active, 25-02-2024, 60d
    section Benchmark calcs
    B1 - atoms                        :active, 15-01-2024, 75d
    B2 - molecules                    :active, 15-02-2024, 75d
    section 1D solid calcs
    S2 - 1D solids                    : 15-04-2024, 90d
    S3 - data analysis + ML           : 01-06-2024, 60d 
    section IC reports
    R1 - Partial report               :active, 01-03-2024, 30d
    R2 - Final report                 : 01-08-2024, 30d
```

## (Updated) detailed tasks

Below we can find a more detailed list of the project's tasks together with a small description and completion evaluation.

| Group      | Task | Description | Completion |
| :---       | :---        |     :-------------------------      |          ---: |
| Learning   | L1. Quantum physics basics | Learn basic Quantum Physics concepts (videos IFT/ICTP-SAIFR and IAM) | ![](https://geps.dev/progress/100?dangerColor=800000&warningColor=ff9900&successColor=006600) |
| Learning   | L2. Python basics          | Learn basic Python programming skills                                | ![](https://geps.dev/progress/100?dangerColor=800000&warningColor=ff9900&successColor=006600) |
| Learning   | L3. Electronic Structure basics | Learn basic theoretical and practical notions of electronic structure calculations (Hartree-Fock, density functional theory, coupled cluster, variational Monte Carlo, etc.) | ![](https://geps.dev/progress/50?dangerColor=800000&warningColor=ff9900&successColor=006600) |
| Benchmarks   | B1.1. Atomic calculations | Run total energy calculations for small atoms (H to Ne) and their ionized versions (and spin states). Use different methods (RHF, UHF, RKS_pbe, RKS_b3lyp, etc.) and basis set sizes ('minao', 'cc-pvdz', 'cc-pvtz', etc.).  | ![](https://geps.dev/progress/100?dangerColor=800000&warningColor=ff9900&successColor=006600) |
| Benchmarks   | B1.2. Analysis atomic calculations | Extrapolate each calculation (atom/ion in given spin state) to the infinite basis set limit. Select the lowest energy instance of the neutral atom and the positive ion. Estimate the first ionization energy. Compare to experimental (NIST) values. | ![](https://geps.dev/progress/85?dangerColor=800000&warningColor=ff9900&successColor=006600) |
| Benchmarks  | B2.1. Molecular calculations | Run total energy calculations for small diatomic molecules (with atoms H to Ne) for different spin states (?). Use different methods (RHF, UHF, RKS_pbe, RKS_b3lyp, etc.) and basis set sizes ('minao', 'cc-pvdz', 'cc-pvtz', etc.). | ![](https://geps.dev/progress/30?dangerColor=800000&warningColor=ff9900&successColor=006600) |
| Benchmarks   | B2.2. Analysis molecular calculations | Extrapolate each calculation (molecule in given spin state?) to the infinite basis set limit. Select the lowest energy spin state and estimate the equilibrium distance and dissociation energy. Compare to experimental (NIST) values. | ![](https://geps.dev/progress/0?dangerColor=800000&warningColor=ff9900&successColor=006600) |
| Learning   | L4. HPC basics | Learn basic notions of High-performance computing. Learn how to use a HPC resource (eg. Carbono@UFABC) | ![](https://geps.dev/progress/70?dangerColor=800000&warningColor=ff9900&successColor=006600) |
| Learning   | L5. Machine Learning basics | Learn basic notions of Machine Learning methods (see paper by Gabriel Schleder, tutorial by Henrique Ferreira, coursera ML course, etc.) | ![](https://geps.dev/progress/5?dangerColor=800000&warningColor=ff9900&successColor=006600) |
| Reports    | R1. Partial IC report | Write the midway IC report. | ![](https://geps.dev/progress/5?dangerColor=800000&warningColor=ff9900&successColor=006600) |
| Solids     | S1.1. Run 1D solid DFT calculations | Run total energy calculations and bandstructure calculations for mono- and di-atomic solids (small atoms H to Ne). | ![](https://geps.dev/progress/0?dangerColor=800000&warningColor=ff9900&successColor=006600) |
| Solids     | S1.2. Plot and finding direct-indirect gap | Plot bandstructures and find if these have a direct or an indirect bandgap.. | ![](https://geps.dev/progress/0?dangerColor=800000&warningColor=ff9900&successColor=006600) |
| Solids     | S2.1. Physical-oriented analysis  | Analyze data (bandgap directness) and correlate it with external properties. | ![](https://geps.dev/progress/0?dangerColor=800000&warningColor=ff9900&successColor=006600) |
| Solids     | S2.2. ML to predict directness  | Train ML to predict bandgap directness and deformation to induce transition. | ![](https://geps.dev/progress/0?dangerColor=800000&warningColor=ff9900&successColor=006600) |
| Reports    | R2. Final IC report | Write the final IC report. | ![](https://geps.dev/progress/0?dangerColor=800000&warningColor=ff9900&successColor=006600) |


