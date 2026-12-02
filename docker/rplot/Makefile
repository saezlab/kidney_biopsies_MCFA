IMAGE_NAME=$(shell grep 'image_name:' config.yaml | cut -d ':' -f2 | tr -d ' "')
TAG=$(shell grep 'tag:' config.yaml | cut -d ':' -f2 | tr -d ' "')

.PHONY: build test push

build:
	docker build -t ${IMAGE_NAME}:${TAG} .

test:
	docker run --rm ${IMAGE_NAME}:${TAG} Rscript tests/test_r_imports.R

push: test
	docker push ${IMAGE_NAME}:${TAG}
