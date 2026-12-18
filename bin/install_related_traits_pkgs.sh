#!/usr/bin/env bash
# ============================================================================
# install_related_traits_pkgs.sh: build hyprcoloc and mvsusieR (with the packages they need) from pinned
# GitHub commits into ONE R library, for bin/run_colocalization.R --mode related_traits.
# ============================================================================
#   bin/install_related_traits_pkgs.sh <R library dir> [hyprcoloc|mvsusie|all]     (default: all)
#
# Why a separate library: mvsusieR 0.3.0 needs susieR >= 0.15.54 (its DESCRIPTION), and the gwas-r env pins
# susieR 0.14.2 for coloc 5.2.3 (envs/gwas-r.yml). The newer susieR goes into this library only; the related-traits
# run puts it first on .libPaths() (--rt_rlib / COLOC_RT_RLIB), the GWAS-vs-QTL coloc run never does.
#
# Why built from source here: none of hyprcoloc, mvsusieR, susieR >= 0.15.54 or mashr was checked as a conda
# package where this was written, and remotes::install_github needs the GitHub API, which some sites block; a
# git fetch of a commit does not. Every package is fetched at the commit below (git fetch --depth 1 <sha>) and
# installed with R CMD INSTALL; the CRAN packages among them come from github.com/cran, the read-only mirror of
# CRAN's sources. A package already loadable from the library (or R's own) is not rebuilt, except the four the
# method rests on (hyprcoloc, susieR, mashr, mvsusieR), which are always built at their pinned commits.
#
# hyprcoloc: jrs95/hyprcoloc 0.0.2 (the fork the cnfoley/hyprcoloc README points to when its C++ does not build).
# Neither it nor cnfoley/hyprcoloc compiles against Eigen 3.4 (RcppEigen 0.3.4): two files index a matrix with
# doubles, which Eigen 3.4 reads as an index list. containers/hyprcoloc/eigen34_index.patch casts those indices to
# Eigen::Index, which is what Eigen 3.3 did implicitly; nothing else changes. Built and tested on R 4.3.3 with
# RcppEigen 0.3.4.0.0 on 18 Dec 2026.
#
# System libraries needed to compile: GMP (arrangements), GSL (mashr, RcppGSL), BLAS/LAPACK (mashr), a Fortran
# compiler (softImpute), a C++17 compiler (Rfast). A missing one stops the build of that package, and this script
# stops (exit 1) naming it; nothing is installed in its place.
# ============================================================================
set -euo pipefail
LIB="${1:?usage: $0 <R library dir> [hyprcoloc|mvsusie|all]}"
WHAT="${2:-all}"
case "$WHAT" in hyprcoloc|mvsusie|all) ;; *) echo "ERROR: second argument must be hyprcoloc, mvsusie or all (got ${WHAT})" >&2; exit 2 ;; esac
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PATCH="${HERE}/../containers/hyprcoloc/eigen34_index.patch"
mkdir -p "$LIB"; LIB="$(cd "$LIB" && pwd)"
command -v git >/dev/null || { echo "ERROR: git is needed" >&2; exit 1; }
command -v R >/dev/null || { echo "ERROR: R is needed" >&2; exit 1; }
WORK="$(mktemp -d)"; trap 'rm -rf "$WORK"' EXIT

# name|owner/repo|commit|always (1 = always build at this commit)
HYPR=(
    "arrangements|randy3k/arrangements|4c33ab3df3d7264a33e32f632f57a03092fe19c0|0"
    "iterpc|randy3k/iterpc|a97e58b0511558801f9cbd39304cfb64f176febc|0"
    "hyprcoloc|jrs95/hyprcoloc|0348bbdd977be731d82e4efda115a9bed63cd44f|1"
)
MVS=(
    "zigg|cran/zigg|c24659f6dffccacaf733744312af1b126b68ea41|0"
    "Rfast|cran/Rfast|8dff98abdf8da3af561c1141390c9a134942e4c4|0"
    "cpp11armadillo|cran/cpp11armadillo|f61d449c0ac900e03abf1864501f07f08eb0bd36|0"
    "softImpute|cran/softImpute|10c21a39d43fe44f7a0c0c88962681081c216f53|0"
    "rmeta|cran/rmeta|a521f0a0f6c6e64f4a6bef63b2fcddc0c25d11c2|0"
    "invgamma|cran/invgamma|b9159efb080ff0c34d8b0fbe2071d3800d68d08d|0"
    "etrunct|cran/etrunct|4f18780f6db7b370696fcd57cc9fddaebdf6f0a6|0"
    "ashr|stephens999/ashr|d3c2b4e43ed3989e0b887000a203ddcb90f3f4be|0"
    "mashr|stephenslab/mashr|cd086f7eaa3271f18317eb34b37561b4d1b929b1|1"
    "susieR|stephenslab/susieR|30aac059e81eeb3f79e04e5db44620b27fdc232d|1"
    "mvsusieR|stephenslab/mvsusieR|e260e2838a0271b1d26da5d78772b061a66199d7|1"
)
LIST=()
[[ "$WHAT" == hyprcoloc || "$WHAT" == all ]] && LIST+=("${HYPR[@]}")
[[ "$WHAT" == mvsusie || "$WHAT" == all ]] && LIST+=("${MVS[@]}")

have() { R_LIBS="${LIB}${R_LIBS:+:${R_LIBS}}" Rscript -e "quit(status = !requireNamespace('$1', quietly = TRUE))" >/dev/null 2>&1; }
for entry in "${LIST[@]}"; do
    IFS='|' read -r name repo sha always <<< "$entry"
    if [[ "$always" == 0 ]] && have "$name"; then echo "ok      ${name} already loadable (not rebuilt)"; continue; fi
    echo "build   ${name} (${repo}@${sha:0:12})"
    src="${WORK}/${name}"; mkdir -p "$src"
    git -C "$src" init -q
    git -C "$src" fetch -q --depth 1 "https://github.com/${repo}" "$sha"
    git -C "$src" checkout -q FETCH_HEAD
    if [[ "$name" == hyprcoloc ]]; then
        rm -f "$src"/src/*.o "$src"/src/*.so          # objects committed to the repository, not for this platform
        git -C "$src" apply --check "$PATCH"
        git -C "$src" apply "$PATCH"
    fi
    if ! R_LIBS="${LIB}${R_LIBS:+:${R_LIBS}}" R CMD INSTALL --no-test-load -l "$LIB" "$src" > "${WORK}/${name}.log" 2>&1; then
        cat "${WORK}/${name}.log" >&2
        echo "ERROR: ${name} did not build (its full log is above); nothing is installed in its place" >&2
        exit 1
    fi
    have "$name" || { echo "ERROR: ${name} built but does not load from ${LIB}" >&2; exit 1; }
    echo "ok      ${name} installed into ${LIB}"
done
echo "done: ${LIB}"
