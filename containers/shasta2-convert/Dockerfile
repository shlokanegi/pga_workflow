# Image the workflow uses to convert anchor JSON into shasta2's binary ExternalAnchors format
# (rule convert_to_shasta2 runs `python3 /workspace/test_shasta2.py convert ...` in it).
#
# Build context: this folder, plus these files from a shasta2 build with the Python module
# (cmake <shasta2> -DBUILD_PYTHON_MODULE=ON; make install) at the commit the image is tagged with:
#   shasta2.so libabpoa.so libpoasta_c.so libtheseus.so Assemble.py
# The module must write the anchor format the assembling binary reads; the workflow uses
# quay.io/shnegi/test-shasta2:b2fe0b9 with shasta2 325b9ac.
#
#   docker build -t <registry>/test-shasta2:<shasta2 commit> .
FROM ubuntu:26.04

ARG DEBIAN_FRONTEND=noninteractive

RUN apt-get update && apt-get install -y --no-install-recommends \
    python3 python3-pip ca-certificates \
    libpython3.14 \
    libboost-program-options1.90.0 \
    libboost-serialization1.90.0 \
    libboost-chrono1.90.0 \
    liblapack3 \
    && rm -rf /var/lib/apt/lists/*

RUN pip3 install click --break-system-packages

# Shasta2 Python module and helper libraries from the local install tree.
COPY shasta2.so libabpoa.so libpoasta_c.so libtheseus.so \
    Assemble.py test_shasta2.py /workspace/

ENV PYTHONPATH=/workspace
ENV LD_LIBRARY_PATH=/workspace

WORKDIR /workspace
