/*
 * optics.h
 *
 *  This code is distributed under the BSD license, a copy of which is
 *  included in the root directory of this package.
 */
#ifndef DXTBX_MODEL_OPTICS_H
#define DXTBX_MODEL_OPTICS_H

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>
#include <string>
#include <scitbx/array_family/tiny.h>
#include <scitbx/constants.h>
#include <scitbx/vec2.h>
#include <scitbx/vec3.h>
#include <dxtbx/error.h>
#include <dxtbx/model/pixel_to_millimeter.h>

namespace dxtbx { namespace model {

  using scitbx::vec2;
  using scitbx::vec3;

  /**
   * The projector lens distortion of electron diffraction patterns.
   *
   * The elliptical, radial, spiral and parabolic terms of Brazda et al.
   * (2022), IUCrJ 9, 735-755, written as a correction e(q) to an observed
   * position q, so that the ideal position is q - e(q). q is a position in
   * the plane of the optics (mm), with its origin on the optical axis, x along
   * lab x and y along lab y. With the coefficients
   *
   *   elliptical (s, a):  e = s (cos 2a (x, -y) + sin 2a (y, x))
   *   radial k:           e = k r^2 (x, y)
   *   spiral k:           e = k r^2 (-y, x)
   *   parabolic (s, a):   e = s (cos a (x^2 + y^2/3, 2xy/3)
   *                              + sin a (2xy/3, y^2 + x^2/3))
   *
   * where r^2 = x^2 + y^2. The elliptical size s has no unit, radial and
   * spiral are in mm^-2 and the parabolic size s is in mm^-1. Directions a are
   * in degrees from lab x towards lab y: the long axis of the observed ellipse,
   * and the direction in which parabolic distortion moves observed positions.
   * Sizes are stored positive, with directions in (-90, 90] for elliptical and
   * (-180, 180] for parabolic distortion. A positive radial term is
   * pincushion distortion, which moves observed positions outwards; a negative
   * one is barrel distortion. A positive spiral term moves observed positions
   * from lab x towards lab y.
   *
   * The axis is the position (mm) of the optical axis on the panel that holds
   * the model (see OpticsPxMmStrategy), so that it moves with the detector.
   *
   * Beyond the clip radius (mm; 0 for none) the correction is held, along each
   * line from the axis, at its value at the clip radius. Within it the
   * correction must change slowly enough to be inverted; without it, a
   * position that cannot be inverted gives NaN.
   */
  class Optics {
  public:
    Optics(vec2<double> axis,
           double clip_radius,
           vec2<double> elliptical = vec2<double>(0, 0),
           double radial = 0,
           double spiral = 0,
           vec2<double> parabolic = vec2<double>(0, 0))
        : axis_(axis),
          clip_radius_(clip_radius),
          elliptical_(normalised(elliptical, 180)),
          radial_(radial),
          spiral_(spiral),
          parabolic_(normalised(parabolic, 360)) {
      if (!(clip_radius >= 0)) {
        throw DXTBX_ERROR("The clip radius of the optics must be >= 0");
      }
      double values[] = {axis[0],
                         axis[1],
                         clip_radius,
                         elliptical[0],
                         elliptical[1],
                         radial,
                         spiral,
                         parabolic[0],
                         parabolic[1]};
      for (std::size_t i = 0; i < 9; ++i) {
        if (!std::isfinite(values[i])) {
          throw DXTBX_ERROR("The values of the optics must be finite");
        }
      }
      double to_rad = scitbx::constants::pi_180;
      c_[0] = elliptical_[0] * std::cos(2 * elliptical_[1] * to_rad);
      c_[1] = elliptical_[0] * std::sin(2 * elliptical_[1] * to_rad);
      c_[2] = radial;
      c_[3] = spiral;
      c_[4] = parabolic_[0] * std::cos(parabolic_[1] * to_rad);
      c_[5] = parabolic_[0] * std::sin(parabolic_[1] * to_rad);
      if (clip_radius > 0 && max_slope(clip_radius) >= max_slope_) {
        throw DXTBX_ERROR(
          "The lens distortion changes too fast within the clip radius to be "
          "inverted: reduce the clip radius");
      }
    }

    vec2<double> axis() const {
      return axis_;
    }

    double clip_radius() const {
      return clip_radius_;
    }

    vec2<double> elliptical() const {
      return elliptical_;
    }

    double radial() const {
      return radial_;
    }

    double spiral() const {
      return spiral_;
    }

    vec2<double> parabolic() const {
      return parabolic_;
    }

    /**
     * The correction at an observed position.
     * @param q The observed position in the plane (mm), from the axis
     * @return The correction e (mm) in the plane
     */
    vec2<double> correction(vec2<double> q) const {
      return unclipped_correction(clipped(q));
    }

    /** @returns The ideal position q - e(q) of an observed position q */
    vec2<double> ideal(vec2<double> q) const {
      return q - correction(q);
    }

    /**
     * The observed position q with q - e(q) = ideal, by Newton's method.
     * @return The observed position, or NaN if the iteration does not converge
     */
    vec2<double> observed(vec2<double> ideal) const {
      vec2<double> q = ideal + correction(ideal);
      for (std::size_t i = 0; i < 100; ++i) {
        vec2<double> p = clipped(q);
        scitbx::af::tiny<double, 4> j = jacobian(p);
        if (p != q) {
          // Beyond the clip radius e(q) = e(c q / |q|), whose Jacobian is
          // J(p) (c / |q|) (I - u u^T) with u = p / c
          double scale = clip_radius_ / q.length();
          vec2<double> u = p / clip_radius_;
          scitbx::af::tiny<double, 4> k(scale * (1 - u[0] * u[0]),
                                        -scale * u[0] * u[1],
                                        -scale * u[0] * u[1],
                                        scale * (1 - u[1] * u[1]));
          j = scitbx::af::tiny<double, 4>(j[0] * k[0] + j[1] * k[2],
                                          j[0] * k[1] + j[1] * k[3],
                                          j[2] * k[0] + j[3] * k[2],
                                          j[2] * k[1] + j[3] * k[3]);
        }
        // Solve (I - J) step = q - e(q) - ideal
        vec2<double> f = q - unclipped_correction(p) - ideal;
        double a = 1 - j[0];
        double b = -j[1];
        double c = -j[2];
        double d = 1 - j[3];
        double det = a * d - b * c;
        vec2<double> step((d * f[0] - b * f[1]) / det, (a * f[1] - c * f[0]) / det);
        q -= step;
        if (step.length_sq() < 1e-20) {
          return q;
        }
      }
      double nan = std::numeric_limits<double>::quiet_NaN();
      return vec2<double>(nan, nan);
    }

    /** @returns The model as text, with every digit */
    std::string to_string() const {
      std::ostringstream s;
      s << std::setprecision(std::numeric_limits<double>::max_digits10)
        << "    axis: " << axis_[0] << ", " << axis_[1] << "\n"
        << "    clip_radius: " << clip_radius_ << "\n"
        << "    elliptical: " << elliptical_[0] << ", " << elliptical_[1] << "\n"
        << "    radial: " << radial_ << "\n"
        << "    spiral: " << spiral_ << "\n"
        << "    parabolic: " << parabolic_[0] << ", " << parabolic_[1] << "\n";
      return s.str();
    }

  private:
    /** The largest slope of the correction that is accepted within the clip
     * radius, which keeps q - e(q) one to one, with a Jacobian far from
     * singular */
    static constexpr double max_slope_ = 0.5;

    /** A size with its direction, with the size positive and the direction in
     * (-period / 2, period / 2] degrees, where period is the symmetry period
     * of the term (180 for elliptical, 360 for parabolic) */
    static vec2<double> normalised(vec2<double> term, double period) {
      double size = term[0];
      double direction = term[1];
      if (size < 0) {
        size = -size;
        direction += period / 2;
      }
      direction -= period * std::ceil(direction / period - 0.5);
      return vec2<double>(size, direction);
    }

    /** @returns q, moved along the line from the axis to the clip radius if
     * it lies beyond it */
    vec2<double> clipped(vec2<double> q) const {
      double r2 = q.length_sq();
      if (clip_radius_ > 0 && r2 > clip_radius_ * clip_radius_) {
        return q * (clip_radius_ / std::sqrt(r2));
      }
      return q;
    }

    /** The correction at q, without the clip radius */
    vec2<double> unclipped_correction(vec2<double> q) const {
      double x = q[0];
      double y = q[1];
      double r2 = x * x + y * y;
      return vec2<double>(c_[0] * x + c_[1] * y + (c_[2] * x - c_[3] * y) * r2
                            + c_[4] * (x * x + y * y / 3) + c_[5] * 2 * x * y / 3,
                          -c_[0] * y + c_[1] * x + (c_[2] * y + c_[3] * x) * r2
                            + c_[4] * 2 * x * y / 3 + c_[5] * (y * y + x * x / 3));
    }

    /** The Jacobian [[a, b], [c, d]] of the correction at q, without the clip
     * radius, as (a, b, c, d) */
    scitbx::af::tiny<double, 4> jacobian(vec2<double> q) const {
      const scitbx::af::tiny<double, 6>& p = c_;
      double x = q[0];
      double y = q[1];
      return scitbx::af::tiny<double, 4>(
        p[0] + p[2] * (3 * x * x + y * y) - p[3] * 2 * x * y + p[4] * 2 * x
          + p[5] * 2 * y / 3,
        p[1] + p[2] * 2 * x * y - p[3] * (x * x + 3 * y * y) + p[4] * 2 * y / 3
          + p[5] * 2 * x / 3,
        p[1] + p[2] * 2 * x * y + p[3] * (3 * x * x + y * y) + p[4] * 2 * y / 3
          + p[5] * 2 * x / 3,
        -p[0] + p[2] * (x * x + 3 * y * y) + p[3] * 2 * x * y + p[4] * 2 * x / 3
          + p[5] * 2 * y);
    }

    /**
     * The largest slope of the correction within a radius of the axis: the
     * largest singular value of its Jacobian, sampled over the disc.
     */
    double max_slope(double radius) const {
      double result = 0;
      for (std::size_t i = 0; i <= 32; ++i) {
        double r = radius * i / 32;
        for (std::size_t j = 0; j < 90; ++j) {
          double angle = 2 * scitbx::constants::pi * j / 90;
          scitbx::af::tiny<double, 4> m =
            jacobian(vec2<double>(r * std::cos(angle), r * std::sin(angle)));
          double a = m[0], b = m[1], c = m[2], d = m[3];
          double s = 0.5
                     * (std::sqrt((a + d) * (a + d) + (c - b) * (c - b))
                        + std::sqrt((a - d) * (a - d) + (b + c) * (b + c)));
          result = std::max(result, s);
        }
      }
      return result;
    }

    vec2<double> axis_;
    double clip_radius_;
    vec2<double> elliptical_;
    double radial_;
    double spiral_;
    vec2<double> parabolic_;
    scitbx::af::tiny<double, 6> c_;
  };

  /**
   * A pixel to millimeter strategy that corrects positions with an Optics model.
   *
   * A position mm on the panel is taken to the plane of the optics as
   * q = M (mm - axis), where the columns of M are the lab x, y components of
   * the panel's fast and slow axes, and back with the inverse of M. Only the
   * directions of the panel axes enter, so the panel may lie anywhere in the
   * hierarchy of the detector. A panel seen from behind (det M < 0) appears
   * mirrored, so that lab x towards lab y is anticlockwise in its image. A
   * panel whose normal is more than 30 degrees from lab z is refused.
   *
   * There is no parallax correction: it does not generally apply to electron
   * diffraction, and dxtbx's uses X-ray attenuation.
   */
  class OpticsPxMmStrategy : public SimplePxMmStrategy {
  public:
    OpticsPxMmStrategy(const Optics& optics) : SimplePxMmStrategy(), optics_(optics) {}

    virtual ~OpticsPxMmStrategy() {}

    virtual std::string name() const {
      return "OpticsPxMmStrategy";
    }

    Optics optics() const {
      return optics_;
    }

    /**
     * The correction at an observed position on a panel.
     * @param panel The panel structure
     * @param mm The observed (x, y) millimeter position
     * @return The correction (mm) along the panel's fast and slow axes, such
     * that the ideal position is mm - correction
     */
    vec2<double> correction(const PanelData& panel, vec2<double> mm) const {
      return from_plane(panel, optics_.correction(to_plane(panel, mm)));
    }

    /**
     * Convert a pixel coordinate to a millimeter coordinate
     * @param panel The panel structure
     * @param xy The (x, y) pixel coordinate
     * @return The (x, y) millimeter coordinate
     */
    vec2<double> to_millimeter(const PanelData& panel, vec2<double> xy) const {
      vec2<double> mm = SimplePxMmStrategy::to_millimeter(panel, xy);
      return optics_.axis() + from_plane(panel, optics_.ideal(to_plane(panel, mm)));
    }

    vec2<double> to_millimeter(const PanelData& panel,
                               vec2<double> xy,
                               double attenuation_length) const {
      return to_millimeter(panel, xy);
    }

    /**
     * Convert a millimeter coordinate to a pixel coordinate
     * @param panel The panel structure
     * @param xy The (x, y) millimeter coordinate
     * @return The (x, y) pixel coordinate, or NaN if it cannot be found
     */
    vec2<double> to_pixel(const PanelData& panel, vec2<double> xy) const {
      vec2<double> q = optics_.observed(to_plane(panel, xy));
      return SimplePxMmStrategy::to_pixel(panel, optics_.axis() + from_plane(panel, q));
    }

    std::string strategy_name() const {
      return "OpticsPxMmStrategy\n" + optics_.to_string();
    }

  private:
    /** The matrix M of the lab x, y components of the fast and slow axes */
    static scitbx::af::tiny<double, 4> plane_matrix(const PanelData& panel) {
      vec3<double> f = panel.get_fast_axis();
      vec3<double> s = panel.get_slow_axis();
      scitbx::af::tiny<double, 4> m(f[0], s[0], f[1], s[1]);
      if (std::abs(m[0] * m[3] - m[1] * m[2])
          < std::cos(30 * scitbx::constants::pi_180)) {
        throw DXTBX_ERROR(
          "The optics cannot be applied to a panel more than 30 degrees from "
          "perpendicular to lab z");
      }
      return m;
    }

    /** A panel position (mm) as a position in the plane, from the axis */
    vec2<double> to_plane(const PanelData& panel, vec2<double> mm) const {
      scitbx::af::tiny<double, 4> m = plane_matrix(panel);
      vec2<double> d = mm - optics_.axis();
      return vec2<double>(m[0] * d[0] + m[1] * d[1], m[2] * d[0] + m[3] * d[1]);
    }

    /** A vector in the plane as a vector along the panel axes (mm) */
    static vec2<double> from_plane(const PanelData& panel, vec2<double> q) {
      scitbx::af::tiny<double, 4> m = plane_matrix(panel);
      double det = m[0] * m[3] - m[1] * m[2];
      return vec2<double>((m[3] * q[0] - m[1] * q[1]) / det,
                          (-m[2] * q[0] + m[0] * q[1]) / det);
    }

    Optics optics_;
  };

}}  // namespace dxtbx::model

#endif /* DXTBX_MODEL_OPTICS_H */
