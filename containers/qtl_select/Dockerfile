# SELECT_QTL_BY_ANCESTRY (modules/local/prepare_qtl_data) runs bin/select_qtl_by_ancestry.py, which imports pandas and
# yaml (PyYAML). The process used the biocontainers pandas:2.0.0 image, which is a pandas-only image: PyYAML was not
# confirmed in it, so a container run could stop at "import yaml". This image holds both, pinned.
#
#   docker build -t gwas-qtl-select:1.0 containers/qtl_select
#
# and set params.qtl_select_container to that tag (it is the default). Both versions were checked to exist as
# cp311 manylinux wheels on PyPI (18 Dec 2026). The last step imports both, so a build that lacks either fails.
FROM python:3.11-slim-bookworm

RUN pip install --no-cache-dir pandas==2.2.3 PyYAML==6.0.2 \
 && python3 -c 'import pandas, yaml; print("pandas", pandas.__version__, "PyYAML", yaml.__version__)'

LABEL org.opencontainers.image.title="gwas-qtl-select" \
      org.opencontainers.image.description="python3 + pandas + PyYAML for bin/select_qtl_by_ancestry.py"
