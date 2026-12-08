IRR ?= ../p-adic-zeta-irrationality
.PHONY: verify joint
verify:
	sha256sum -c allprime_capacity_finite_packet_certificate_sha256.txt
	sha256sum -c packet_recheck_sha256.txt
	@set -eu; t=$$(mktemp); trap 'rm -f "$$t"' EXIT; \
	python3 -I allprime_capacity_finite_packet_certificate.py > "$$t"; \
	cmp "$$t" allprime_capacity_finite_packet_certificate_output.txt; \
	uv run packet_recheck.py > "$$t"; \
	cmp "$$t" packet_recheck_output.txt

joint: verify
	$(MAKE) -C "$(IRR)" verify
	PYTHONDONTWRITEBYTECODE=1 uv run joint_check.py "$(IRR)"
