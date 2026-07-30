all:
	bash build.sh

clean:
	rm -f *.o *.mod ApameRun
	rm -f surface_*.vtp volume_*.vts *.vtm flow_*.vtm flow_*_*.vt?
	rm -f off_body_velocity_*.vtk off_body_velocity.pos
	rm -f velocity.pos remesh.pos *.log fort.2

.PHONY: all clean
