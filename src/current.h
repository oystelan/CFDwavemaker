#ifndef CFDWM_CURRENT_H
#define CFDWM_CURRENT_H

#include <functional>
#include <memory>
#include <string>
#include <vector>

/* Slowly varying current and water level from an ocean-model netCDF file
   ([current data] section). The expected layout is the met.no NorKyst800
   ZDEPTHS product (fixed depth levels), but any CF-style file with

       time(time)                      "<unit> since <date>"
       depth(depth)                    positive down [m]
       lon(Y,X), lat(Y,X)              WGS84 degrees
       h(Y,X)                          bottom depth [m] (optional)
       zeta(time,Y,X)                  level [m] (optional)
       u_eastward(time,depth,Y,X)      east component [m/s]
       v_northward(time,depth,Y,X)     north component [m/s]

   is read. Land and below-bottom cells carry _FillValue (or NaN).

   Coordinates: every source node is mapped lon/lat -> UTM (given zone,
   standard forward series, no proj dependency), shifted by (x_shift,
   y_shift) and rotated into the domain frame. Queries are located on that
   (curvilinear) node set by an affine guess + Newton inverse-bilinear in
   the containing quad, and interpolated bilinearly. The projection of the
   file itself (polar stereographic for NorKyst800) is only reported; all
   grid parameters come from the file.

   Vectors: u/v are TRUE east/north components. UTM grid north differs from
   true north by the meridian convergence gamma = (lon - lon0) sin(lat)
   (lon0 the zone's central meridian), so the vector is first rotated into
   the UTM grid frame, (u_g, v_g) = (u cos g - v sin g, u sin g + v cos g),
   and then by the user 'rotation' into the domain frame.

   Fill rules:
     - a quad with some wet corners: bilinear with the weights renormalised
       over the wet corners;
     - a quad with no wet corner at the surface (land, or outside the file
       footprint): horizontal_fill -- 'zero' returns 0, 'nearest' serves the
       nearest wet column, 'extrapolate' fits a least-squares plane through
       the three nearest wet columns (two: linear, one: that column);
     - levels below the bottom of an otherwise wet column: vertical_fill --
       'nearest' holds the deepest valid level, 'zero' returns 0. The same
       rule applies above the top level.
     - zeta always uses 'nearest'.
   Vertical: linear between levels. Time: linear between the two bracketing
   slices, which are the only slices held in memory.

   Threading: the two slices live in an immutable snapshot that is swapped
   atomically by update() (the serial hook, wave_force_update). Per-point
   evaluation only reads a snapshot, so it is safe from OpenMP threads with
   no critical section. Should a query arrive for a time outside the loaded
   bracket (a host that never calls wave_force_update), the slices are
   refreshed under a critical section as a fallback. Under MPI every rank
   reads the (small) file itself; there is no communication. */

struct CurrentSettings {
	std::string filename;
	std::string time_t0;          // yyyymmddHHMMSS, UTC, simulation t = 0
	int    utm_zone = 0;
	bool   utm_zone_set = false;
	double x_shift = 0.;          // domain x = easting  - x_shift
	double y_shift = 0.;          // domain y = northing - y_shift
	double rotation = 0.;         // domain x-axis from east, degrees CCW
	double level_shift = 0.;      // added to zeta [m]
	bool   use_level = true;      // false: ignore zeta
	int    horizontal_fill = 1;   // 0 zero, 1 nearest, 2 extrapolate
	int    vertical_fill = 1;     // 0 zero, 1 nearest
	int    preserve = 0;          // 0 velocity, 1 transport (scale by h_source/h_local)
	int    dispersion = 0;        // 0 none, 1 mean: the irregular components are Doppler shifted with the boundary-mean surface current (reference-time value for the wavenumbers, time-varying ramped value in the phase advance, v3.8.2)
	std::string var_u = "u_eastward";
	std::string var_v = "v_northward";
	std::string var_zeta = "zeta";
	std::string var_depth = "depth";
	std::string var_h = "h";
};

class Current {
public:
	Current() {}
	~Current();   // closes the netCDF file

	// Open the file, check the layout, map the grid into the domain frame
	// and load the two slices bracketing t = 0. footprint = {xmin, xmax,
	// ymin, ymax} in the domain frame (the lsgrid bounds) is used for the
	// startup report and the footprint mean; when !footprint_given the file
	// footprint is used instead. h_local(x, y) returns the local still-water
	// depth of the host (for 'preserve transport'). Returns false (with a
	// message) on failure. Without NETCDF_enable it always fails with the
	// "recompile" message.
	bool load(const CurrentSettings& s, const double footprint[4],
		bool footprint_given, double (*h_local)(double, double));

	bool active() const { return active_; }

	// Serial update hook: make sure the slices bracketing simulation time t
	// are loaded. Collective in the sense that every rank/thread owner calls
	// it from the same place; it is not thread safe against itself.
	void update(double t);

	// Current velocity in the domain frame at (x, y, z, t), z relative to
	// the still water level (negative down), ramped. Read-only.
	void uv(double x, double y, double z, double t, double& u, double& v) const;

	// Level zeta + level_shift at (x, y, t) [m]; 0 when use_level is off.
	// Not ramped. Read-only.
	double elev(double x, double y, double t) const;

	// Footprint-mean surface current in the domain frame at time t (ramped
	// like uv()). Returns false and U = V = 0 when inactive.
	bool mean(double t, double& U, double& V) const;

	// Same without the ramp (startup report)
	bool mean_unramped(double t, double& U, double& V) const;

	// Boundary mean (v3.8.2): the unramped surface current averaged along
	// the sides of the footprint box flagged in sides[4] = {left, right,
	// bottom, top} (all four when none is flagged), wet samples only. This
	// is the Doppler current of 'dispersion mean': the current the waves
	// meet where they enter the domain, rather than the area mean.
	bool mean_boundary(double t, const int sides[4], double& U, double& V) const;

	// Time ramp of the velocity (the level is never ramped): the [ramps]
	// current ramp, installed by the reader; 1 when none is installed.
	void set_ramp(std::function<double(double)> f) { ramp_fn_ = std::move(f); }

	// Time coverage of the file in simulation seconds (t = 0 at time_t0).
	bool time_coverage(double& t_first, double& t_last) const;

	const CurrentSettings& settings() const { return set_; }

private:
	// one time slice of the file
	struct Slice {
		int index = -1;
		double t_epoch = 0.;              // seconds since 1970-01-01 UTC
		std::vector<double> u, v;         // [nz][ny][nx], NaN = fill
		std::vector<double> zeta;         // [ny][nx], NaN = fill (empty if absent)
	};
	// the two bracketing slices; immutable once published
	struct Pair {
		Slice s0, s1;
	};
	// where a query point sits on the source grid
	struct Loc {
		double x = 0., y = 0.;    // the query point (domain frame)
		bool inside = false;      // located inside a quad of the node set
		int i = 0, j = 0;         // lower-left node of that quad
		double a = 0., b = 0.;    // bilinear coordinates within the quad
		int node = 0;             // nearest node (clamped to the grid)
		int corner[4] = {0, 0, 0, 0};   // node indices of the quad corners
		double w[4] = {0., 0., 0., 0.}; // bilinear weights of the corners
	};

	bool open_and_check(const std::string& path);
	bool read_slice(int n, Slice& out) const;
	bool load_pair(double t_epoch, std::shared_ptr<const Pair>& out) const;
	bool ensure_loaded(double t) const;
	void report() const;
	void build_affine();
	void build_nearest();

	void locate(double x, double y, Loc& loc) const;
	// horizontal value of a [ny][nx] field level at loc. Returns false when
	// no value can be produced (dry level in a wet column, or fill 'zero').
	// column_wet says whether the quad has a wet corner at the surface.
	bool interp_level(const double* field, const Loc& loc, bool column_wet,
		int fill, double& out) const;
	// profile of (u, v) at loc from one slice, interpolated to depth d
	// (positive down). Returns false when the column is dry under the fill.
	bool profile_uv(const Slice& s, const Loc& loc, bool column_wet, double d,
		double& u, double& v) const;
	bool column_is_wet(const Loc& loc) const;
	double h_source_at(const Loc& loc, bool column_wet) const;
	// meridian convergence at loc [rad]: angle from true north to UTM grid
	// north, positive east of the central meridian (grid north east of true)
	double convergence_at(const Loc& loc) const;
	double ramp_factor(double t) const;
	void uv_impl(double x, double y, double z, double t, bool ramped,
		double& u, double& v) const;
	bool mean_impl(double t, bool ramped, double& U, double& V) const;

	// static part
	CurrentSettings set_;
	bool active_ = false;
	int ncid_ = -1;
	int varid_u_ = -1, varid_v_ = -1, varid_zeta_ = -1, varid_time_ = -1;
	bool has_zeta_ = false, has_h_ = false;
	size_t nx_ = 0, ny_ = 0, nz_ = 0, nt_ = 0;
	double fill_u_ = 0., fill_v_ = 0., fill_zeta_ = 0.;
	bool fill_u_set_ = false, fill_v_set_ = false, fill_zeta_set_ = false;
	double scale_u_ = 1., off_u_ = 0., scale_v_ = 1., off_v_ = 0.;
	double scale_zeta_ = 1., off_zeta_ = 0.;
	std::vector<double> tfile_;       // epoch seconds per slice
	std::vector<double> depth_;       // positive down [m]
	std::vector<double> xd_, yd_;     // node positions in the domain frame
	std::vector<double> gam_;         // meridian convergence per node [rad]
	std::vector<double> h_;           // source bottom depth (NaN on land)
	std::vector<char>   wet_;         // surface wet mask per node (from slice 0)
	std::vector<int>    nearest_;     // nearest wet node per node (-1: none)
	double epoch0_ = 0.;              // epoch of simulation t = 0
	double cosr_ = 1., sinr_ = 0.;    // rotation into the domain frame
	// affine fit (i, j) <- (x, y) for the locate() start guess
	double aff_[6] = {0., 0., 0., 0., 0., 0.};
	double fxmin_ = 0., fxmax_ = 0., fymin_ = 0., fymax_ = 0.;  // file footprint, domain frame
	double mean_box_[4] = {0., 0., 0., 0.};   // box of the footprint mean
	bool mean_box_given_ = false;             // true: lsgrid bounds, false: file footprint
	std::string mapping_report_;
	double (*h_local_)(double, double) = nullptr;
	std::function<double(double)> ramp_fn_;

	// dynamic part: the loaded slice pair
	mutable std::shared_ptr<const Pair> pair_;
};

#endif // CFDWM_CURRENT_H
