# Build manylinux wheels for bbp.
# Build image: docker build --platform=linux/amd64 -t bbp-manylinux .
# Build wheel: docker run --rm --platform=linux/amd64 -v "$PWD":/srv/bbp bbp-manylinux
# Result:      dist/bbp-*-py3-none-manylinux_2_28_x86_64.whl
FROM quay.io/pypa/manylinux_2_28_x86_64

# gcc/make come with the image; add the Fortran compiler for the same toolset
RUN dnf install -y gcc-toolset-14-gcc-gfortran wget && dnf clean all

# FFTW 3 (double and single), static + PIC so the binaries need no FFTW at runtime
ARG FFTW_VERSION=3.3.8
RUN set -e; cd /tmp \
    && wget -q https://g-3a9041.a78b8.36fe.data.globus.org/bbp/releases/22.4.0/fftw-${FFTW_VERSION}.tar.gz \
    && tar -xzf fftw-${FFTW_VERSION}.tar.gz && cd fftw-${FFTW_VERSION} \
    && ./configure --enable-shared=no --with-pic && make -j"$(nproc)" && make install && make distclean \
    && ./configure --enable-shared=no --with-pic --enable-float && make -j"$(nproc)" && make install \
    && cd / && rm -rf /tmp/fftw-*

ENV FFTW_INCDIR=/usr/local/include FFTW_LIBDIR=/usr/local/lib

WORKDIR /srv/bbp

# Build the wheel with a Python from the image, then tag it manylinux
CMD ["bash", "-ec", "/opt/python/cp310-cp310/bin/pip wheel --no-deps -w /tmp/raw . && auditwheel repair --plat manylinux_2_28_x86_64 -w dist /tmp/raw/*.whl"]
