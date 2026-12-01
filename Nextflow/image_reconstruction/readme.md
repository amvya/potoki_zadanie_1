# Container Image Reconstruction

## 1. Overview

This directory contains Apptainer definition files (`.def`) used to rebuild the container images employed in the POWB project:

- **POWB-BLAST**
- **POWB-PYTHON**

Due to their large size, the pre-built `.sif` images are not stored directly in the GitHub repository.

Instead, `.def` definition files and their corresponding Conda environment configuration files (`.yml`), stored in the `envs/` directory, are provided. This allows users to independently reconstruct the container images on their own machines.

---

## 2. Repository Structure

The files required to reconstruct the container images are located in the following directories:

    main/
    ├── envs/
    │   ├── powblast.yml
    │   └── powbpython.yml
    │
    └── image_reconstruction/
        ├── README.md
        ├── powb-blast.def
        └── powb-python.def

File descriptions:

| File | Description |
|---|---|
| `powb-blast.def` | POWB-BLAST container definition |
| `powb-python.def` | POWB-PYTHON container definition |
| `powblast.yml` | Dependency specification for the POWB-BLAST environment |
| `powbpython.yml` | Dependency specification for the POWB-PYTHON environment |

---

## 3. Requirements

Before building the container images, make sure that the following are available:

- Apptainer (version 4.2.1 or compatible).
- Internet access.
- Sufficient free disk space.
- Access to the project repository.

On systems requiring administrator privileges, building container images may require `sudo` or an appropriate Apptainer configuration.

---

## 4. Preparation

**Important:** All build commands must be executed from the repository root directory (`main/`), as the `.def` files use relative paths to access the `envs/` directory.

Do not move the `.def` or `.yml` files without updating the corresponding paths.

---

## 5. Rebuilding Container Images

### 5.1. POWB-BLAST

To rebuild the POWB-BLAST image, run:

    apptainer build powb-blast.sif image_reconstruction/powb-blast.def

Once the process is complete, the `powb-blast.sif` file will be created in the repository root directory.

### 5.2. POWB-PYTHON

To rebuild the POWB-PYTHON image, run:

    apptainer build powb-python.sif image_reconstruction/powb-python.def

Once the process is complete, the `powb-python.sif` file will be created in the repository root directory.

---

## 6. Image Verification

After building the images, you can verify that they have been created successfully:

    apptainer inspect powb-blast.sif
    apptainer inspect powb-python.sif

You can also test whether the containers work correctly.

POWB-BLAST verification:

    apptainer exec powb-blast.sif blastn -version

POWB-PYTHON verification:

    apptainer exec powb-python.sif python --version

---

## 7. Dependency Information

Conda environments are defined in separate YAML files located in the `envs/` directory.

- `powblast.yml` contains the dependencies required by POWB-BLAST.
- `powbpython.yml` contains the dependencies required by POWB-PYTHON.

During the image build process, these files are copied into the containers and used by Micromamba to install the required packages.

Changes to the YAML files may affect the final contents and functionality of the container images.

---

## 8. Important Notes

- The `.def` and `.yml` files must be available in their respective locations within the repository.
- The original `.sif` files are not required to rebuild the container images.
- Building the images requires downloading the base Docker image and the necessary dependencies.
- Build time depends on Internet connection speed and the number of packages being installed.
- Rebuilding an image does not guarantee an identical `.sif` file, as package versions and external dependencies may change over time.

---

## 9. Summary

By providing the `.def` and `.yml` files, this repository enables users to independently rebuild the POWB-BLAST and POWB-PYTHON container images without storing large binary `.sif` files in GitHub.

To reconstruct the images, simply clone the repository, install Apptainer, and execute the appropriate `apptainer build` command from the project root directory.
