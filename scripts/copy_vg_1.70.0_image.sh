#!/usr/bin/env bash
set -ex
# Official vg 1.70.0 image (tag v1.70.0), pinned by digest. HPRC built the v2.1 pangenome's giraffe indexes
# with vg 1.70.0, and vg 1.76 and later refuse their distance index, so giraffe maps to those files with
# this version. skopeo refuses a source with both a tag and a digest, so only the digest is given. The tag
# is a multi-platform list, so --all copies every platform and the copy keeps the source digest.
SOURCE_IMAGE="docker://quay.io/vgteam/vg@sha256:0945667220ea05705506db425286e750b09ca3cb795705c96fa0f8e8e41561a2"
IMAGE_NAME="vg"
IMAGE_TAG="1.70.0"

gcloud auth configure-docker australia-southeast1-docker.pkg.dev
skopeo copy --all ${SOURCE_IMAGE} docker://australia-southeast1-docker.pkg.dev/cpg-common/images/${IMAGE_NAME}:${IMAGE_TAG}
