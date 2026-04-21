SUITE = ASAP-BFT ASAP-CC ASAP-KD ASAP-KC MCORE

.PHONY: all clean $(SUITE)

all: $(SUITE)

$(SUITE):
	$(MAKE) -C $@

clean:
	@for d in $(SUITE); do $(MAKE) -C $$d clean; done