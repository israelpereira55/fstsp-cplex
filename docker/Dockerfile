# ---------------------------------------------------------------
# Dockerfile — CPLEX Studio 22.1.1 + C++/CPLEX C API build env
#
# Put these files next to the Dockerfile BEFORE building:
#   - cplex_studio2211.linux_x86_64.bin     (the installer you have)
#   - installer.properties                  (silent-install response file)
#   - fstsp.cpp                             (your C++ source, optional)
#
# Build:
#   docker build -t fstsp-cplex .
#
# Run interactively (mount your working dir into the container):
#   docker run --rm -it -v "$PWD":/work -w /work fstsp-cplex
# ---------------------------------------------------------------

FROM ubuntu:24.04

# --- copy the CPLEX installer and the silent-install response file
WORKDIR /tmp/cplex-install
COPY cplex_studio2211.linux_x86_64.bin  /tmp/cplex-install/installer.bin
COPY installer.properties               /tmp/cplex-install/installer.properties

RUN apt-get update && apt-get install -y --no-install-recommends \
        default-jre-headless \
        g++ \
        make \
    && chmod +x /tmp/cplex-install/installer.bin \
    && /tmp/cplex-install/installer.bin -f /tmp/cplex-install/installer.properties -i silent \
    && rm -rf /tmp/cplex-install \
    && apt-get purge -y --auto-remove default-jre-headless \
    && rm -rf /var/lib/apt/lists/*

# --- environment variables for CPLEX -----------------------------
ENV CPLEX_HOME=/opt/ibm/ILOG/CPLEX_Studio2211
ENV CPLEX_INC="$CPLEX_HOME/cplex/include"
ENV CPLEX_LIB="$CPLEX_HOME/cplex/lib/x86-64_linux/static_pic"
ENV CONCERT_INC="$CPLEX_HOME/concert/include"
ENV CONCERT_LIB="$CPLEX_HOME/concert/lib/x86-64_linux/static_pic"
ENV PATH="$CPLEX_HOME/cplex/bin/x86-64_linux:$PATH"
ENV LD_LIBRARY_PATH=""
ENV LD_LIBRARY_PATH="$CPLEX_LIB:$CONCERT_LIB:${LD_LIBRARY_PATH}"

# Interactive shell by default
CMD ["/bin/bash"]
