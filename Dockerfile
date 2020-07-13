FROM rocker/shiny:3.6.1

RUN apt-get update && apt-get install -y libtiff-dev \
    libjpeg-dev libfftw3-dev libhdf5-dev libssl-dev \
    libxml2-dev libgmp3-dev     

ADD etc/ /etc/shiny-server/
COPY ./packages.R packages.R

COPY global.R /srv/shiny-server/
COPY server.R /srv/shiny-server/
COPY ui.r /srv/shiny-server/


RUN Rscript packages.R

