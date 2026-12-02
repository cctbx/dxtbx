/*
 * pixel_to_millimeter.h
 *
 *  Copyright (C) 2013 Diamond Light Source
 *
 *  Author: James Parkhurst
 *
 *  This code is distributed under the BSD license, a copy of which is
 *  included in the root directory of this package.
 */
#ifndef DXTBX_MODEL_PIXEL_TO_MILLIMETER_H
#define DXTBX_MODEL_PIXEL_TO_MILLIMETER_H

#include <scitbx/vec2.h>
#include <dxtbx/model/parallax_correction.h>
#include <dxtbx/model/panel_data.h>
#include <dxtbx/error.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <string>

namespace dxtbx { namespace model {

  using scitbx::vec2;

  /**
   * Base class for the pixel to millimeter strategy
   */
  class PxMmStrategy {
  public:
    /** Virtual destructor */
    virtual ~PxMmStrategy() {}

    /** @returns the name */
    virtual std::string name() const = 0;

    /**
     * Convert a pixel coordinate to a millimeter coordinate
     * @param panel The panel structure
     * @param xy The (x, y) pixel coordinate
     * @return The (x, y) millimeter coordinate
     */
    virtual vec2<double> to_millimeter(const PanelData &panel,
                                       vec2<double> xy) const = 0;

    virtual double attenuation_length(const PanelData &panel, vec2<double> xy) const {
      return std::numeric_limits<double>::quiet_NaN();
    }

    virtual vec2<double> to_millimeter(const PanelData &panel,
                                       vec2<double> xy,
                                       double attenuation_length) const = 0;

    /**
     * Convert a millimeter coordinate to a pixel coordinate
     * @param panel The panel structure
     * @param xy The (x, y) millimeter coordinate
     * @return The (x, y) pixel coordinate
     */
    virtual vec2<double> to_pixel(const PanelData &panel, vec2<double> xy) const = 0;

    virtual std::string strategy_name() const {
      throw DXTBX_ERROR("Overload me");
      return std::string();
    }

    /** @returns True/False this is the same as the other */
    bool operator==(const PxMmStrategy &other) const {
      return strategy_name() == other.strategy_name();
    }

    /** @returns True/False this is not the same as the other */
    bool operator!=(const PxMmStrategy &other) const {
      return !(*this == other);
    }
  };

  /**
   * The simple pixel to millimeter strategy. Multiply the pixel coordinate
   * by the pixel size and vice versa.
   */
  class SimplePxMmStrategy : public PxMmStrategy {
  public:
    /** Virtual destructor */
    virtual ~SimplePxMmStrategy() {}

    /** @returns the name */
    virtual std::string name() const {
      return "SimplePxMmStrategy";
    }

    /**
     * Convert a pixel coordinate to a millimeter coordinate
     * @param panel The panel structure
     * @param xy The (x, y) pixel coordinate
     * @return The (x, y) millimeter coordinate
     */
    vec2<double> to_millimeter(const PanelData &panel, vec2<double> xy) const {
      vec2<double> pixel_size = panel.get_pixel_size();
      return vec2<double>(xy[0] * pixel_size[0], xy[1] * pixel_size[1]);
    }

    virtual vec2<double> to_millimeter(const PanelData &panel,
                                       vec2<double> xy,
                                       double attenuation_length) const {
      // Ignore attenuation length if not handling explicitly
      return SimplePxMmStrategy::to_millimeter(panel, xy);
    };

    /**
     * Convert a millimeter coordinate to a pixel coordinate
     * @param panel The panel structure
     * @param xy The (x, y) millimeter coordinate
     * @return The (x, y) pixel coordinate
     */
    vec2<double> to_pixel(const PanelData &panel, vec2<double> xy) const {
      vec2<double> pixel_size = panel.get_pixel_size();
      return vec2<double>(xy[0] / pixel_size[0], xy[1] / pixel_size[1]);
    }

    std::string strategy_name() const {
      return std::string("SimplePxMmStrategy\n");
    }
  };

  /**
   * The parallax corrected strategy. From the simple conversion, then
   * perform a parallax correction.
   */
  class ParallaxCorrectedPxMmStrategy : public SimplePxMmStrategy {
  public:
    ParallaxCorrectedPxMmStrategy(double mu, double t0) : mu_(mu), t0_(t0) {
      DXTBX_ASSERT(mu > 0);
      DXTBX_ASSERT(t0 > 0);
    }

    /** Virtual destructor */
    virtual ~ParallaxCorrectedPxMmStrategy() {}

    /** @returns the name */
    virtual std::string name() const {
      return "ParallaxCorrectedPxMmStrategy";
    }

    /** @returns the linear attenuation coefficient (mm^-1) */
    double mu() const {
      return mu_;
    }

    /** @returns the sensor thickness (mm) */
    double t0() const {
      return t0_;
    }

    virtual double attenuation_length(const PanelData &panel, vec2<double> xy) const {
      // Convert to s1 for attenuation
      vec2<double> xy_for_pc = SimplePxMmStrategy::to_millimeter(panel, xy);
      vec3<double> s1 = panel.get_origin() + xy_for_pc[0] * panel.get_fast_axis()
                        + xy_for_pc[1] * panel.get_slow_axis();
      s1 = s1.normalize();

      return dxtbx::model::attenuation_length(
        mu_, t0_, s1, panel.get_fast_axis(), panel.get_slow_axis(), panel.get_origin());
    }

    /**
     * Convert a pixel coordinate to a millimeter coordinate
     * @param panel The panel structure
     * @param xy The (x, y) pixel coordinate
     * @return The (x, y) millimeter coordinate
     */
    vec2<double> to_millimeter(const PanelData &panel, vec2<double> xy) const {
      return parallax_correction_inv(mu_,
                                     t0_,
                                     SimplePxMmStrategy::to_millimeter(panel, xy),
                                     panel.get_fast_axis(),
                                     panel.get_slow_axis(),
                                     panel.get_origin());
    }

    vec2<double> to_millimeter(const PanelData &panel,
                               vec2<double> xy,
                               double attenuation_length) const {
      return parallax_correction_inv(
        SimplePxMmStrategy::to_millimeter(panel, xy, attenuation_length),
        panel.get_fast_axis(),
        panel.get_slow_axis(),
        panel.get_origin(),
        attenuation_length);
    }
    /**
     * Convert a millimeter coordinate to a pixel coordinate
     * @param panel The panel structure
     * @param xy The (x, y) millimeter coordinate
     * @return The (x, y) pixel coordinate
     */
    vec2<double> to_pixel(const PanelData &panel, vec2<double> xy) const {
      return SimplePxMmStrategy::to_pixel(panel,
                                          parallax_correction(mu_,
                                                              t0_,
                                                              xy,
                                                              panel.get_fast_axis(),
                                                              panel.get_slow_axis(),
                                                              panel.get_origin()));
    }

    std::string mu_t0() const {
      std::ostringstream stringStream;
      stringStream << "    mu: " << mu_ << "\n    t0: " << t0_ << "\n";
      return stringStream.str();
    }

    std::string strategy_name() const {
      return std::string("ParallaxCorrectedPxMmStrategy\n") + mu_t0();
    }

    /** @returns True/False this is the same as the other */
    bool operator==(const ParallaxCorrectedPxMmStrategy &other) const {
      return SimplePxMmStrategy::operator==(other) && mu_ == other.mu_
             && t0_ == other.t0_;
    }

    /** @returns True/False this is not the same as the other */
    bool operator!=(const ParallaxCorrectedPxMmStrategy &other) const {
      return !(*this == other);
    }

  protected:
    double mu_;
    double t0_;
  };

  namespace detail {

    /**
     * Find the pixel position p that a dx, dy offset map corrects to a given
     * ideal pixel position, that is p - offset(p) = ideal, where offset(p) is
     * the map value for the pixel containing p. The map is constant within a
     * pixel, so the search ends when a step stays in the same pixel, and then
     * the result is exact. Where the map changes across a pixel edge so that
     * no position is exact, the search stops after a fixed number of steps,
     * within the change of the map across that edge.
     */
    inline vec2<double> offset_map_inverse(
      const scitbx::af::versa<double, scitbx::af::c_grid<2> > &dx,
      const scitbx::af::versa<double, scitbx::af::c_grid<2> > &dy,
      vec2<double> ideal) {
      const int max_steps = 10;
      const int n_slow = dx.accessor()[0];
      const int n_fast = dx.accessor()[1];
      vec2<double> px = ideal;
      int i_last = -1;
      int j_last = -1;
      for (int step = 0; step < max_steps; ++step) {
        int i = std::min(std::max((int)std::floor(px[0]), 0), n_fast - 1);
        int j = std::min(std::max((int)std::floor(px[1]), 0), n_slow - 1);
        if (i == i_last && j == j_last) {
          break;
        }
        px = vec2<double>(ideal[0] + dx(j, i), ideal[1] + dy(j, i));
        i_last = i;
        j_last = j;
      }
      return px;
    }

  }  // namespace detail

  /**
   * The parallax corrected strategy with offset applied.
   */
  class OffsetPxMmStrategy : public SimplePxMmStrategy {
  public:
    /*
     * dx, dy here are pixel offsets in fast, slow directions to map
     * ideal readout position to true readout position - these are
     * *added* to the real valued pixel position when going from mm
     * to pixel
     *
     * Note that the equality operators for this class don't explicitly
     * check the dx, dy offsets for equality.
     */

    OffsetPxMmStrategy(scitbx::af::versa<double, scitbx::af::c_grid<2> > dx,
                       scitbx::af::versa<double, scitbx::af::c_grid<2> > dy)
        : SimplePxMmStrategy(), dx_(dx), dy_(dy) {
      DXTBX_ASSERT(dx_.accessor().all_eq(dy_.accessor()));
    }

    /** Virtual destructor */
    virtual ~OffsetPxMmStrategy() {}

    /** @returns the name */
    virtual std::string name() const {
      return "OffsetPxMmStrategy";
    }

    /** @returns the x correction */
    scitbx::af::versa<double, scitbx::af::c_grid<2> > dx() const {
      return dx_;
    }

    /** @returns the y correction */
    scitbx::af::versa<double, scitbx::af::c_grid<2> > dy() const {
      return dy_;
    }

    /**
     * Convert a pixel coordinate to a millimeter coordinate
     * @param panel The panel structure
     * @param xy The (x, y) pixel coordinate
     * @return The (x, y) millimeter coordinate
     */
    vec2<double> to_millimeter(const PanelData &panel, vec2<double> xy) const {
      // Check map size
      DXTBX_ASSERT(dx_.accessor().all_eq(dy_.accessor()));
      DXTBX_ASSERT(dx_.accessor()[0] == panel.get_image_size()[1]);
      DXTBX_ASSERT(dx_.accessor()[1] == panel.get_image_size()[0]);

      // Apply the correction
      int i = (int)std::floor(xy[0]);
      int j = (int)std::floor(xy[1]);
      if (i < 0) i = 0;
      if (j < 0) j = 0;
      if (i >= dx_.accessor()[1]) i = dx_.accessor()[1] - 1;
      if (j >= dx_.accessor()[0]) j = dx_.accessor()[0] - 1;
      double dx = dx_(j, i);
      double dy = dy_(j, i);

      xy[0] -= dx;
      xy[1] -= dy;

      // reverse the parallax correction
      vec2<double> mm = SimplePxMmStrategy::to_millimeter(panel, xy);

      return mm;
    }

    vec2<double> to_millimeter(const PanelData &panel,
                               vec2<double> xy,
                               double attenuation_length) const {
      return to_millimeter(panel, xy);
    }

    /**
     * Convert a millimeter coordinate to a pixel coordinate
     * @param panel The panel structure
     * @param xy The (x, y) millimeter coordinate
     * @return The (x, y) pixel coordinate
     */
    vec2<double> to_pixel(const PanelData &panel, vec2<double> xy) const {
      // Check map size
      DXTBX_ASSERT(dx_.accessor().all_eq(dy_.accessor()));
      DXTBX_ASSERT(dx_.accessor()[0] == panel.get_image_size()[1]);
      DXTBX_ASSERT(dx_.accessor()[1] == panel.get_image_size()[0]);

      // Map to the ideal pixel position, then find the observed position
      vec2<double> px = SimplePxMmStrategy::to_pixel(panel, xy);
      return detail::offset_map_inverse(dx_, dy_, px);
    }

    std::string strategy_name() const {
      return std::string("OffsetPxMmStrategy");
    }

  protected:
    scitbx::af::versa<double, scitbx::af::c_grid<2> > dx_;
    scitbx::af::versa<double, scitbx::af::c_grid<2> > dy_;
  };

  /**
   * The parallax corrected strategy with offset applied.
   */
  class OffsetParallaxCorrectedPxMmStrategy : public ParallaxCorrectedPxMmStrategy {
  public:
    /*
     * dx, dy here are pixel offsets in fast, slow directions to map
     * ideal readout position to true readout position - these are
     * *added* to the real valued pixel position when going from mm
     * to pixel
     *
     * Note that the equality operators for this class don't explicitly
     * check the dx, dy offsets for equality.
     */

    OffsetParallaxCorrectedPxMmStrategy(
      double mu,
      double t0,
      scitbx::af::versa<double, scitbx::af::c_grid<2> > dx,
      scitbx::af::versa<double, scitbx::af::c_grid<2> > dy)
        : ParallaxCorrectedPxMmStrategy(mu, t0), dx_(dx), dy_(dy) {
      DXTBX_ASSERT(mu > 0);
      DXTBX_ASSERT(t0 > 0);
      DXTBX_ASSERT(dx_.accessor().all_eq(dy_.accessor()));
    }

    /** Virtual destructor */
    virtual ~OffsetParallaxCorrectedPxMmStrategy() {}

    /** @returns the name */
    virtual std::string name() const {
      return "OffsetParallaxCorrectedPxMmStrategy";
    }

    /** @returns the x correction */
    scitbx::af::versa<double, scitbx::af::c_grid<2> > dx() const {
      return dx_;
    }

    /** @returns the y correction */
    scitbx::af::versa<double, scitbx::af::c_grid<2> > dy() const {
      return dy_;
    }

    /**
     * Convert a pixel coordinate to a millimeter coordinate
     * @param panel The panel structure
     * @param xy The (x, y) pixel coordinate
     * @return The (x, y) millimeter coordinate
     */
    vec2<double> to_millimeter(const PanelData &panel, vec2<double> xy) const {
      // Check map size
      DXTBX_ASSERT(dx_.accessor().all_eq(dy_.accessor()));
      DXTBX_ASSERT(dx_.accessor()[0] == panel.get_image_size()[1]);
      DXTBX_ASSERT(dx_.accessor()[1] == panel.get_image_size()[0]);

      // Apply the correction
      int i = (int)std::floor(xy[0]);
      int j = (int)std::floor(xy[1]);
      if (i < 0) i = 0;
      if (j < 0) j = 0;
      if (i >= dx_.accessor()[1]) i = dx_.accessor()[1] - 1;
      if (j >= dx_.accessor()[0]) j = dx_.accessor()[0] - 1;
      double dx = dx_(j, i);
      double dy = dy_(j, i);

      xy[0] -= dx;
      xy[1] -= dy;

      // reverse the parallax correction
      vec2<double> mm = ParallaxCorrectedPxMmStrategy::to_millimeter(panel, xy);

      return mm;
    }

    vec2<double> to_millimeter(const PanelData &panel,
                               vec2<double> xy,
                               double attenuation_length) const {
      throw DXTBX_ERROR("to millimeter with attenutation length not yet implemented");
      return to_millimeter(panel, xy);  // dummy value
    }

    /**
     * Convert a millimeter coordinate to a pixel coordinate
     * @param panel The panel structure
     * @param xy The (x, y) millimeter coordinate
     * @return The (x, y) pixel coordinate
     */
    vec2<double> to_pixel(const PanelData &panel, vec2<double> xy) const {
      // Check map size
      DXTBX_ASSERT(dx_.accessor().all_eq(dy_.accessor()));
      DXTBX_ASSERT(dx_.accessor()[0] == panel.get_image_size()[1]);
      DXTBX_ASSERT(dx_.accessor()[1] == panel.get_image_size()[0]);

      // Map to the ideal pixel position, then find the observed position
      vec2<double> px = ParallaxCorrectedPxMmStrategy::to_pixel(panel, xy);
      return detail::offset_map_inverse(dx_, dy_, px);
    }

    std::string strategy_name() const {
      return std::string("OffsetParallaxCorrectedPxMmStrategy\n") + mu_t0();
    }

  protected:
    scitbx::af::versa<double, scitbx::af::c_grid<2> > dx_;
    scitbx::af::versa<double, scitbx::af::c_grid<2> > dy_;
  };

}}  // namespace dxtbx::model

#endif /* DXTBX_MODEL_PIXEL_TO_MILLIMETER_H */
