# syntax=docker/dockerfile:1.7
ARG MICROMAMBA_IMAGE=docker.io/mambaorg/micromamba:2.10.0-debian12-slim@sha256:9240d062c31af45efe9d3e5dfd68d6f27eac8ef136ae5d9ce5943958a2291923
FROM ${MICROMAMBA_IMAGE} AS release
USER root
COPY linux-64.explicit /tmp/linux-64.explicit
RUN micromamba create -y -p /opt/runtime -f /tmp/linux-64.explicit && micromamba clean -a -y
RUN apt-get update && apt-get install -y --no-install-recommends aria2 && rm -rf /var/lib/apt/lists/*
ADD --checksum=sha256:18c25295a52f96e3a14557d3253d286d70cfc82030cda9aff25da978c983b973 https://files.pythonhosted.org/packages/67/0e/aa699b07ebfa8517ac4a86cfe852af0656fb3dcd10c7b65c9ad3848b1001/cami_opal-1.0.14-py311-none-any.whl /tmp/opal.whl
RUN /opt/runtime/bin/python -m zipfile -e /tmp/opal.whl /opt/opal && rm /tmp/opal.whl
ENV PATH=/opt/cami/tools:/opt/runtime/bin:/usr/local/bin:/usr/bin:/bin PYTHONPATH=/opt/opal PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 PYTHONHASHSEED=0 MALLOC_ARENA_MAX=4
WORKDIR /opt/cami
COPY profile_cli.py reference_io.py prepare_references.py assemble_submission.py kernels.zip reference_lock.json decision.json ssr1_choices.tsv linux-64.explicit README.md LICENSE THIRD_PARTY_NOTICES.md ./
COPY kernels/ kernels/
COPY tests/ tests/
COPY tools/ tools/
RUN cd tools && chmod 755 minimap2 sylph && sha256sum -c binaries.sha256 && test "$(./minimap2 --version)" = "2.31-r1302" && test "$(./sylph --version)" = "sylph 1.0.0"
RUN chmod -R a+rX /opt/cami
USER $MAMBA_USER
RUN /opt/runtime/bin/python -B -m unittest discover -s tests -p 'test_standalone.py'
ENTRYPOINT ["/opt/runtime/bin/python","-B","/opt/cami/profile_cli.py"]
