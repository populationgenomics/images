#!/usr/bin/env bash
set -ex
# Official vg 1.73.0 image (tag v1.73.0), pinned by digest. Google trained the pangenome-aware
# DeepVariant 1.11 models on graphs subsampled with vg 1.70-1.73. From 1.72, vg reads the haplotype
# index and GBZ written by cactus 3.3.0's vg and has vg haplotypes --ban-sample; 1.73 also fixes a 1.72
# regression in vg clip, depth and simplify (and possibly deconstruct and call), so we take 1.73.
# skopeo refuses a source with both a tag and a digest, so only the digest is given. The tag is a
# multi-platform list, so --all copies every platform and the copy keeps the source digest.
SOURCE_IMAGE="docker://quay.io/vgteam/vg@sha256:92c1d3e9e8050de6fe014a68cddbbd8b55d48868394a6a86a6b6e1163e8a3d27"
IMAGE_NAME="vg"
IMAGE_TAG="1.73.0"

gcloud auth configure-docker australia-southeast1-docker.pkg.dev
skopeo copy --all ${SOURCE_IMAGE} docker://australia-southeast1-docker.pkg.dev/cpg-common/images/${IMAGE_NAME}:${IMAGE_TAG}
