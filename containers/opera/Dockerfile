# OPERA (Wu et al. 2023, Cell Genomics 3:100344, PMID 37601976) for modules/local/opera_multiomics and
# bin/run_colocalization.R --methods opera. Holds the official static binary and the pipeline's wrapper's needs.
#
#   docker build -t gwas-opera:2024-04-02 containers/opera
#
# The binary: opera_Linux.zip from the OPERA repository (github.com/wuyangf7/OPERA, file opera_Linux.zip in the
# main branch; the README's installation section names it). The repository has no releases, so the file is pinned
# by checksum: OPERA_ZIP_SHA256 is the sha256 of the zip fetched on 18 Dec 2026 (binary opera_Linux/opera_Linux
# dated 2 Apr 2024 inside it, sha256 1dd0b249824bb56a9f373ef5006d83398e604c325d780cd0be7dc4a7b38e0ce3). If the
# repository replaces the zip, this build FAILS at the checksum step: fetch the new zip, check what changed, and
# update both checksums here and in docs/methods/OPERA_QTL.md. Nothing is built from an unchecked download.
#
# BESD files are made with OPERA's own --qfile --make-besd (OPERA carries SMR's data-management code). The SMR
# program itself is optional: its official download location could not be verified from the build session, so it
# has no default. Give both SMR_URL and SMR_SHA256 to add it; one without the other stops the build.
FROM python:3.11-slim-bookworm

ARG OPERA_ZIP_URL=https://raw.githubusercontent.com/wuyangf7/OPERA/main/opera_Linux.zip
ARG OPERA_ZIP_SHA256=1ff9bd3ccf4545804df3dd63710df9ed4e5fec730f52dbc9f18f531f58ef00b2
ARG OPERA_BIN_SHA256=1dd0b249824bb56a9f373ef5006d83398e604c325d780cd0be7dc4a7b38e0ce3
ARG SMR_URL=
ARG SMR_SHA256=

RUN apt-get update \
 && apt-get install -y --no-install-recommends ca-certificates curl unzip procps \
 && rm -rf /var/lib/apt/lists/* \
 && pip install --no-cache-dir pandas==2.2.3

RUN set -eu; \
    curl -fsSL -o /tmp/opera_Linux.zip "${OPERA_ZIP_URL}"; \
    echo "${OPERA_ZIP_SHA256}  /tmp/opera_Linux.zip" | sha256sum -c -; \
    unzip -q /tmp/opera_Linux.zip 'opera_Linux/opera_Linux' -d /tmp/opera; \
    echo "${OPERA_BIN_SHA256}  /tmp/opera/opera_Linux/opera_Linux" | sha256sum -c -; \
    install -m 0755 /tmp/opera/opera_Linux/opera_Linux /usr/local/bin/opera_Linux; \
    ln -s /usr/local/bin/opera_Linux /usr/local/bin/opera; \
    rm -rf /tmp/opera /tmp/opera_Linux.zip

RUN set -eu; \
    if [ -n "${SMR_URL}" ] || [ -n "${SMR_SHA256}" ]; then \
      if [ -z "${SMR_URL}" ] || [ -z "${SMR_SHA256}" ]; then echo "SMR_URL and SMR_SHA256 go together" >&2; exit 1; fi; \
      curl -fsSL -o /tmp/smr.download "${SMR_URL}"; \
      echo "${SMR_SHA256}  /tmp/smr.download" | sha256sum -c -; \
      case "${SMR_URL}" in \
        *.zip) mkdir /tmp/smr && unzip -q /tmp/smr.download -d /tmp/smr \
               && f="$(find /tmp/smr -type f -name 'smr*' -perm -u+x | head -1)" \
               && [ -n "$f" ] && install -m 0755 "$f" /usr/local/bin/smr ;; \
        *) install -m 0755 /tmp/smr.download /usr/local/bin/smr ;; \
      esac; \
      rm -rf /tmp/smr /tmp/smr.download; \
    fi

# The binary is run once with no flags so the build log shows it starts in this image; what it prints and
# its exit status for an empty command line were not checked in the build session, so neither is tested here
RUN (opera_Linux 2>&1 || true) | head -5; test -x /usr/local/bin/opera

ENV OPERA_BIN=/usr/local/bin/opera_Linux
LABEL org.opencontainers.image.title="gwas-opera" \
      org.opencontainers.image.description="OPERA static binary (github.com/wuyangf7/OPERA, pinned by sha256) + python3/pandas for bin/opera_tools.py"
