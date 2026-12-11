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
#include <scitbx/array_family/ref.h>
#include <dxtbx/model/parallax_correction.h>
#include <dxtbx/model/panel_data.h>
#include <dxtbx/error.h>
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

    /**
     * Convert pixel coordinates to millimeter coordinates, using the given
     * attenuation length for every point. This is the conversion each
     * strategy implements. It takes many points so that a caller converting
     * many points, such as the pixel corners of a shoebox, makes one virtual
     * call rather than one per point.
     * @param panel The panel structure
     * @param xy The (x, y) pixel coordinates
     * @param attenuation_length The attenuation length (mm)
     * @param mm The (x, y) millimeter coordinates, the same size as xy. It may
     *           be the same array as xy.
     */
    virtual void to_millimeter(const PanelData &panel,
                               scitbx::af::const_ref<vec2<double> > xy,
                               double attenuation_length,
                               scitbx::af::ref<vec2<double> > mm) const = 0;

    /** The same conversion for a single point */
    vec2<double> to_millimeter(const PanelData &panel,
                               vec2<double> xy,
                               double attenuation_length) const {
      vec2<double> mm;
      to_millimeter(panel,
                    scitbx::af::const_ref<vec2<double> >(&xy, 1),
                    attenuation_length,
                    scitbx::af::ref<vec2<double> >(&mm, 1));
      return mm;
    }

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
    using PxMmStrategy::to_millimeter;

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

    /** The attenuation length is not used */
    virtual void to_millimeter(const PanelData &panel,
                               scitbx::af::const_ref<vec2<double> > xy,
                               double attenuation_length,
                               scitbx::af::ref<vec2<double> > mm) const {
      DXTBX_ASSERT(mm.size() == xy.size());
      for (std::size_t i = 0; i < xy.size(); ++i) {
        mm[i] = SimplePxMmStrategy::to_millimeter(panel, xy[i]);
      }
    }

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
    using SimplePxMmStrategy::to_millimeter;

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

    void to_millimeter(const PanelData &panel,
                       scitbx::af::const_ref<vec2<double> > xy,
                       double attenuation_length,
                       scitbx::af::ref<vec2<double> > mm) const {
      SimplePxMmStrategy::to_millimeter(panel, xy, attenuation_length, mm);
      vec3<double> fast = panel.get_fast_axis();
      vec3<double> slow = panel.get_slow_axis();
      vec3<double> origin = panel.get_origin();
      for (std::size_t i = 0; i < mm.size(); ++i) {
        mm[i] = parallax_correction_inv(mm[i], fast, slow, origin, attenuation_length);
      }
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

  /**
   * The parallax corrected strategy with offset applied.
   */
  class OffsetPxMmStrategy : public SimplePxMmStrategy {
  public:
    using SimplePxMmStrategy::to_millimeter;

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

    /** The attenuation length is not used */
    void to_millimeter(const PanelData &panel,
                       scitbx::af::const_ref<vec2<double> > xy,
                       double attenuation_length,
                       scitbx::af::ref<vec2<double> > mm) const {
      DXTBX_ASSERT(mm.size() == xy.size());
      for (std::size_t i = 0; i < xy.size(); ++i) {
        mm[i] = OffsetPxMmStrategy::to_millimeter(panel, xy[i]);
      }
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

      // Do a naive mapping first
      vec2<double> px = SimplePxMmStrategy::to_pixel(panel, xy);

      // Apply the correction
      int i = (int)std::floor(px[0]);
      int j = (int)std::floor(px[1]);
      if (i < 0) i = 0;
      if (j < 0) j = 0;
      if (i >= dx_.accessor()[1]) i = dx_.accessor()[1] - 1;
      if (j >= dx_.accessor()[0]) j = dx_.accessor()[0] - 1;
      double dx = dx_(j, i);
      double dy = dy_(j, i);
      px[0] += dx;
      px[1] += dy;

      return px;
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
    using ParallaxCorrectedPxMmStrategy::to_millimeter;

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

    void to_millimeter(const PanelData &panel,
                       scitbx::af::const_ref<vec2<double> > xy,
                       double attenuation_length,
                       scitbx::af::ref<vec2<double> > mm) const {
      throw DXTBX_ERROR("to millimeter with attenutation length not yet implemented");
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

      // Do a naive mapping first
      vec2<double> px = ParallaxCorrectedPxMmStrategy::to_pixel(panel, xy);

      // Apply the correction
      int i = (int)std::floor(px[0]);
      int j = (int)std::floor(px[1]);
      if (i < 0) i = 0;
      if (j < 0) j = 0;
      if (i >= dx_.accessor()[1]) i = dx_.accessor()[1] - 1;
      if (j >= dx_.accessor()[0]) j = dx_.accessor()[0] - 1;
      double dx = dx_(j, i);
      double dy = dy_(j, i);
      px[0] += dx;
      px[1] += dy;

      return px;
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
