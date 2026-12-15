// Probe for the [current data] reader tests: initialize from ./waveinput.dat,
// then answer queries read from stdin, one per line:
//
//   A                 -> "A <wave_CurrentActive>"
//   U x y z t         -> "U <wave_CurrentU>"
//   V x y z t         -> "V <wave_CurrentV>"
//   E x y t           -> "E <wave_CurrentElev>"
//   M t               -> "M <ok> <U> <V>"          (wave_CurrentMean)
//   X x y z t         -> "X <wave_VeloX>"
//   Y x y z t         -> "Y <wave_VeloY>"
//   Z x y z t         -> "Z <wave_VeloZ>"
//   S x y t           -> "S <wave_SurfElev>"
//   F t               -> "F"                        (wave_force_update)
//   D x y             -> "D <wave_LocalDepth>"
//
// Build (run_test.py does this):
//   g++ -std=c++11 -O2 -fopenmp probe.cpp -I../../src \
//       ../../builds/linux64/libCFDwavemaker_openmp.a -lgfortran -lnetcdf \
//       -o probe
#include <cstdio>
#include <iostream>
#include <sstream>
#include <string>
#include "CFDwavemaker.h"

int main() {
	if (wave_Initialize() != 0) {
		printf("PROBE-FAIL: wave_Initialize\n");
		return 1;
	}
	std::string line;
	while (std::getline(std::cin, line)) {
		std::istringstream ss(line);
		std::string cmd;
		if (!(ss >> cmd)) continue;
		double x = 0., y = 0., z = 0., t = 0.;
		if (cmd == "A") {
			printf("A %d\n", wave_CurrentActive());
		}
		else if (cmd == "U" || cmd == "V" || cmd == "X" || cmd == "Y" || cmd == "Z") {
			ss >> x >> y >> z >> t;
			double v = 0.;
			if (cmd == "U") v = wave_CurrentU(x, y, z, t);
			else if (cmd == "V") v = wave_CurrentV(x, y, z, t);
			else if (cmd == "X") v = wave_VeloX(x, y, z, t);
			else if (cmd == "Y") v = wave_VeloY(x, y, z, t);
			else v = wave_VeloZ(x, y, z, t);
			printf("%s %.12e\n", cmd.c_str(), v);
		}
		else if (cmd == "E" || cmd == "S") {
			ss >> x >> y >> t;
			double v = (cmd == "E") ? wave_CurrentElev(x, y, t) : wave_SurfElev(x, y, t);
			printf("%s %.12e\n", cmd.c_str(), v);
		}
		else if (cmd == "M") {
			ss >> t;
			double U = -99., V = -99.;
			int ok = wave_CurrentMean(t, &U, &V);
			printf("M %d %.12e %.12e\n", ok, U, V);
		}
		else if (cmd == "F") {
			ss >> t;
			wave_force_update(t);
			printf("F\n");
		}
		else if (cmd == "D") {
			ss >> x >> y;
			printf("D %.12e\n", wave_LocalDepth(x, y));
		}
		else {
			printf("? %s\n", cmd.c_str());
		}
		fflush(stdout);
	}
	wave_Cleanup();
	return 0;
}
