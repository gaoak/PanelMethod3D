all:
	bash build.sh

clean:
	rm -f *.o *.mod ApameRun
	rm -f potential.dat added_mass.dat *.log fort.2

.PHONY: all clean
