SUITE = BFT CC KD KC

.PHONY: all clean $(SUITE)

all: $(SUITE)

BFT CC KD KC:
	$(MAKE) -C $@

clean:
	@for d in $(SUITE); do $(MAKE) -C $$d clean; done