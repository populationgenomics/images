#!/usr/bin/env bash
set -ex
# Google's pangenome-aware DeepVariant build SN485356 (tag pangenome_aware_deepvariant-SN485356,
# DeepVariant 1.11.0-rc3), pinned by digest. It has two tools the released 1.10.0 lacks: friday_subsample,
# which subsamples a pangenome to the haplotypes closest to a sample, and construct_gbz_base_db, which
# turns the subsampled graph into the database DeepVariant reads. skopeo refuses a source with both a
# tag and a digest, so only the digest is given. The tag is a single linux/amd64 image, not a platform
# list, so the copy keeps this digest.
SOURCE_IMAGE="docker://docker.io/google/deepvariant@sha256:8457b4ab4cf3ee2df22d602216d14359ecf0670d5b492e093f12875c2e9838e4"
IMAGE_NAME="deepvariant"
IMAGE_TAG="pangenome_aware_deepvariant-SN485356"

gcloud auth configure-docker australia-southeast1-docker.pkg.dev
skopeo copy ${SOURCE_IMAGE} docker://australia-southeast1-docker.pkg.dev/cpg-common/images/${IMAGE_NAME}:${IMAGE_TAG}
