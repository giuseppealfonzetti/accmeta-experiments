# Readme


- [<span class="toc-section-number">1</span> Intro](#intro)
- [<span class="toc-section-number">2</span> Structure](#structure)
- [<span class="toc-section-number">3</span> How to use the
  container](#how-to-use-the-container)
  - [<span class="toc-section-number">3.1</span> Command
    line](#command-line)
  - [<span class="toc-section-number">3.2</span>
    Interactive](#interactive)
    - [<span class="toc-section-number">3.2.1</span> Positron dev
      container](#positron-dev-container)
    - [<span class="toc-section-number">3.2.2</span> RStudio web
      UI](#rstudio-web-ui)

# Intro

This repository allows to reproduce the simulation and real data
experiments from the paper *“Bias-corrected inference for meta-analysis
of diagnostic accuracy studies via iterative bootstrap”*. Package
versions are pinned with `renv`, while system-level reproducibility is
enabled by a `.devcontainer` configuration. The estimators presented in
the paper have been implemented in the companion package
[accmeta](https://github.com/giuseppealfonzetti/accmeta).

The structure of the repository is reported below, as well as the
instructions to use the container.

# Structure

- `analysis/`

  - `analysis.qmd`: main `quarto` document reproducing the figures and
    tables of the paper from `results/fits_light.rds`,
    `results/coverage.rds` and `results/real_data.rds`. Writes an `html`
    file into `_output/analysis/` and the paper figures and tables to
    `_output/paper/`.
  - `study.R`: the simulation study. Slow (several hours on 8 cores). It
    finishes by writing `results/fits_light.rds` and
    `results/coverage.rds`.
  - `real_data.R`: fits TLMM, TGLMM and IB to the five datasets of
    Section 5.1 and TGLMM and IB to the telomerase data of Section 5.2.
    Writes `results/real_data.rds`.

- `results/`: simulation and real-data results.

- `_output/`: final generated output.

# How to use the container

The following assumes you work on a unix-based system with `docker`
installed.

## Command line

1.  Build the container image.

    ``` bash
    docker build -f .devcontainer/Dockerfile -t accmeta .
    ```

2.  Run the simulation study (several hours on 8 cores). Writes
    `results/fits_light.rds` and `results/coverage.rds`.

    ``` bash
    docker run --rm -v "$PWD":/home/rstudio/project -w /home/rstudio/project accmeta \
      Rscript analysis/study.R
    ```

3.  Fit the real-data examples. Writes `results/real_data.rds`.

    ``` bash
    docker run --rm -v "$PWD":/home/rstudio/project -w /home/rstudio/project accmeta \
      Rscript analysis/real_data.R
    ```

4.  Render the report to `_output/analysis/` and the paper figures and
    tables to `_output/paper/`.

    ``` bash
    docker run --rm -v "$PWD":/home/rstudio/project -w /home/rstudio/project accmeta \
      quarto render
    ```

## Interactive

Two possible options:

### Positron dev container

Open the project folder in Positron IDE and run *Dev Containers: Reopen
in Container* from the command palette. Positron builds its own image,
so step 1 above is not required.

### RStudio web UI

After building the docker image (Step 1. above), spin up the webui

``` bash
docker run -d --name rstudio -p 8787:8787 -e DISABLE_AUTH=true \
  -v "$PWD":/home/rstudio/project accmeta
```

Open <http://localhost:8787> for an interactive session.

Stop the webui

``` bash
docker rm -f rstudio
```
