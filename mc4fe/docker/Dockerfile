# syntax=docker/dockerfile:1
# Build, test and package MC4FE with GCC 14 on Ubuntu 24.04.
#   (from this folder) docker build -f docker/Dockerfile -t mc4fe .
#   docker run --rm mc4fe                       # runs every chapter example
#   docker run --rm mc4fe mc4fe_ch05_quasi_monte_carlo
ARG UBUNTU=24.04

FROM ubuntu:${UBUNTU} AS build
ARG DEBIAN_FRONTEND=noninteractive
RUN apt-get update \
 && apt-get install -y --no-install-recommends g++-14 cmake ninja-build ca-certificates \
 && rm -rf /var/lib/apt/lists/*
WORKDIR /src
COPY CMakeLists.txt CMakePresets.json ./
COPY include include
COPY examples examples
COPY tests tests
ARG BUILD_TYPE=Release
ARG NATIVE=OFF
RUN cmake -S . -B build -G Ninja -DCMAKE_CXX_COMPILER=g++-14 -DCMAKE_BUILD_TYPE=${BUILD_TYPE} -DMC4FE_NATIVE=${NATIVE} \
 && cmake --build build -j"$(nproc)" \
 && ctest --test-dir build --output-on-failure -j"$(nproc)" \
 && cmake --install build --prefix /opt/mc4fe

# Small runtime image: Ubuntu 24.04's libstdc++6 already comes from GCC 14.
FROM ubuntu:${UBUNTU} AS runtime
COPY --from=build /opt/mc4fe /opt/mc4fe
COPY docker/run-examples.sh /opt/mc4fe/bin/run-examples
ENV PATH=/opt/mc4fe/bin:${PATH}
RUN useradd -m mc && chmod +x /opt/mc4fe/bin/run-examples
USER mc
CMD ["run-examples"]
