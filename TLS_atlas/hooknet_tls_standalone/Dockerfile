# Mirrors the upstream TF/ASAP runtime, with fixed source revisions and dependencies.
FROM tensorflow/tensorflow:2.9.3-gpu

ARG TLS_COMMIT=573680a5b962b1acae88cdeb6f8b1c9597570539
ARG HOOKNET_COMMIT=3f2a28a4e91c7d4e70502ee11a50fb10c798ef65
ARG WSD_COMMIT=78dd18bae9cc0ff59e572d30c18555794e2ef1b6
ARG ASAP_SHA256=5336119c28039c4e0d175e6a8fad02407d1ffe619ea4ad60e18f763a44507120
ENV DEBIAN_FRONTEND=noninteractive PYTHONDONTWRITEBYTECODE=1 TF_CPP_MIN_LOG_LEVEL=2

RUN apt-get update \
    && apt-get install --no-install-recommends --yes ca-certificates curl git libvips-dev libopenslide0 python3-cairo \
    && curl --fail --location --retry 3 -o /tmp/asap.deb \
       "https://github.com/computationalpathologygroup/ASAP/releases/download/ASAP-2.1-%28Nightly%29/ASAP-2.1-Ubuntu2004.deb" \
    && echo "${ASAP_SHA256}  /tmp/asap.deb" | sha256sum --check - \
    && apt-get install --no-install-recommends --yes /tmp/asap.deb \
    && ldconfig \
    && rm -f /tmp/asap.deb \
    && rm -rf /var/lib/apt/lists/*

ENV PYTHONPATH=/opt/ASAP/bin:/opt/pathology-hooknet-tls
ENV LD_LIBRARY_PATH=/opt/ASAP/bin:/opt/ASAP/lib:${LD_LIBRARY_PATH}
COPY requirements.txt /tmp/requirements.txt
RUN python3 -m pip install --no-cache-dir pip==24.3.1 setuptools==68.2.2 wheel==0.41.3 \
    && python3 -m pip install --no-cache-dir -r /tmp/requirements.txt \
    && python3 -m pip install --no-cache-dir --no-deps \
       "git+https://github.com/DIAGNijmegen/pathology-whole-slide-data.git@${WSD_COMMIT}" \
       "git+https://github.com/DIAGNijmegen/pathology-hooknet.git@${HOOKNET_COMMIT}" \
    && mkdir -p /opt/pathology-hooknet-tls \
    && curl --fail --location --retry 3 \
       "https://github.com/DIAGNijmegen/pathology-hooknet-tls/archive/${TLS_COMMIT}.tar.gz" \
       | tar --extract --gzip --strip-components=1 --directory=/opt/pathology-hooknet-tls \
    && python3 -m pip check

COPY container/ /runner/
COPY UPSTREAM.json /runner/UPSTREAM.json
RUN python3 /runner/doctor.py --allow-cpu
WORKDIR /runner
CMD ["python3", "/runner/doctor.py"]
