FROM ubuntu:noble

# GMT 6 and the headers needed by HC's GMT based tools, see README.md
RUN apt-get update && \
  DEBIAN_FRONTEND='noninteractive' \
  DEBCONF_NONINTERACTIVE_SEEN='true' \
  apt-get install --yes \
    libnetcdf-dev \
    gmt \
    libgmt-dev \
    gfortran \
    build-essential \
    git \
    curl \
    cmake

RUN useradd \
  --create-home \
  hc_user

USER hc_user

WORKDIR /home/hc_user

# GMT 6 is the default, see README.md
RUN git clone 'https://github.com/geodynamics/hc'; cd hc; make all;
ENV PATH="/home/hc_user/hc/bin:${PATH}"
