FROM rocker/tidyverse:4.6.1

ENV RENV_PATHS_LIBRARY=/renv/library
ENV RENV_CONFIG_CACHE_SYMLINKS=FALSE
ENV RENV_CONFIG_SANDBOX_ENABLED=FALSE

WORKDIR /project
RUN mkdir -p renv

COPY renv.lock .Rprofile ./
COPY renv/activate.R renv/settings.json renv/

RUN --mount=type=cache,target=/renv/cache \
    RENV_PATHS_CACHE=/renv/cache R -s -e "renv::restore()"

RUN mkdir -p /home/rstudio/.config/rstudio && \
    echo '{"initial_working_directory":"~/project"}' \
      > /home/rstudio/.config/rstudio/rstudio-prefs.json && \
    chown -R rstudio:rstudio /home/rstudio/.config
