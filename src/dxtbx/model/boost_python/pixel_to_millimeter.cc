/*
 * pixel_to_millimeter.cc
 *
 *  Copyright (C) 2013 Diamond Light Source
 *
 *  Author: James Parkhurst
 *
 *  This code is distributed under the BSD license, a copy of which is
 *  included in the root directory of this package.
 */
#include <memory>
#include <boost/python.hpp>
#include <boost/python/def.hpp>
#include <scitbx/array_family/flex_types.h>
#include <scitbx/array_family/shared.h>
#include <dxtbx/model/panel.h>
#include <dxtbx/model/pixel_to_millimeter.h>
#include <dxtbx/model/optics.h>

namespace dxtbx { namespace model { namespace boost_python {

  using namespace boost::python;

  static OffsetPxMmStrategy* OffsetPxMmStrategy_init(
    scitbx::af::versa<double, scitbx::af::flex_grid<> > dx,
    scitbx::af::versa<double, scitbx::af::flex_grid<> > dy) {
    DXTBX_ASSERT(dx.accessor().all().size() == 2);
    DXTBX_ASSERT(dy.accessor().all().size() == 2);
    DXTBX_ASSERT(dx.accessor().all().all_eq(dy.accessor().all()));

    std::size_t ysize = dx.accessor().all()[0];
    std::size_t xsize = dx.accessor().all()[1];

    scitbx::af::c_grid<2> grid(ysize, xsize);
    scitbx::af::versa<double, scitbx::af::c_grid<2> > dx2(dx.handle(), grid);
    scitbx::af::versa<double, scitbx::af::c_grid<2> > dy2(dy.handle(), grid);

    return new OffsetPxMmStrategy(dx2, dy2);
  }

  static OffsetParallaxCorrectedPxMmStrategy* OffsetParallaxCorrectedPxMmStrategy_init(
    double mu,
    double t0,
    scitbx::af::versa<double, scitbx::af::flex_grid<> > dx,
    scitbx::af::versa<double, scitbx::af::flex_grid<> > dy) {
    DXTBX_ASSERT(dx.accessor().all().size() == 2);
    DXTBX_ASSERT(dy.accessor().all().size() == 2);
    DXTBX_ASSERT(dx.accessor().all().all_eq(dy.accessor().all()));

    std::size_t ysize = dx.accessor().all()[0];
    std::size_t xsize = dx.accessor().all()[1];

    scitbx::af::c_grid<2> grid(ysize, xsize);
    scitbx::af::versa<double, scitbx::af::c_grid<2> > dx2(dx.handle(), grid);
    scitbx::af::versa<double, scitbx::af::c_grid<2> > dy2(dy.handle(), grid);

    return new OffsetParallaxCorrectedPxMmStrategy(mu, t0, dx2, dy2);
  }

  struct PxMmStrategyPickleSuite : boost::python::pickle_suite {
    static boost::python::tuple getinitargs(const PxMmStrategy& obj) {
      return boost::python::make_tuple();
    }
  };

  struct ParallaxCorrectedPxMmStrategyPickleSuite : boost::python::pickle_suite {
    static boost::python::tuple getinitargs(const ParallaxCorrectedPxMmStrategy& obj) {
      return boost::python::make_tuple(obj.mu(), obj.t0());
    }
  };

  struct OffsetPxMmStrategyPickleSuite : boost::python::pickle_suite {
    static boost::python::tuple getinitargs(const OffsetPxMmStrategy& obj) {
      return boost::python::make_tuple(obj.dx(), obj.dy());
    }
  };

  struct OffsetParallaxCorrectedPxMmStrategyPickleSuite : boost::python::pickle_suite {
    static boost::python::tuple getinitargs(
      const OffsetParallaxCorrectedPxMmStrategy& obj) {
      return boost::python::make_tuple(obj.mu(), obj.t0(), obj.dx(), obj.dy());
    }
  };

  struct OpticsPickleSuite : boost::python::pickle_suite {
    static boost::python::tuple getinitargs(const Optics& obj) {
      return boost::python::make_tuple(obj.axis(),
                                       obj.clip_radius(),
                                       obj.elliptical(),
                                       obj.radial(),
                                       obj.spiral(),
                                       obj.parabolic());
    }
  };

  struct OpticsPxMmStrategyPickleSuite : boost::python::pickle_suite {
    static boost::python::tuple getinitargs(const OpticsPxMmStrategy& obj) {
      return boost::python::make_tuple(obj.optics());
    }
  };

  static scitbx::af::shared<vec2<double> > Optics_correction_array(
    const Optics& optics,
    scitbx::af::const_ref<vec2<double> > q) {
    scitbx::af::shared<vec2<double> > result(q.size());
    for (std::size_t i = 0; i < q.size(); ++i) {
      result[i] = optics.correction(q[i]);
    }
    return result;
  }

  static scitbx::af::shared<vec2<double> > OpticsPxMmStrategy_correction_array(
    const OpticsPxMmStrategy& strategy,
    const Panel& panel,
    scitbx::af::const_ref<vec2<double> > mm) {
    scitbx::af::shared<vec2<double> > result(mm.size());
    for (std::size_t i = 0; i < mm.size(); ++i) {
      result[i] = strategy.correction(panel, mm[i]);
    }
    return result;
  }

  static vec2<double> OpticsPxMmStrategy_correction(const OpticsPxMmStrategy& strategy,
                                                    const Panel& panel,
                                                    vec2<double> mm) {
    return strategy.correction(panel, mm);
  }

  vec2<double> to_millimeter(PxMmStrategy& strategy, Panel& panel, tiny<double, 2> xy) {
    return strategy.to_millimeter(panel, xy);
  }

  void export_pixel_to_millimeter() {
    class_<PxMmStrategy, boost::noncopyable>("PxMmStrategy", no_init)
      .def("to_millimeter", to_millimeter, (arg("panel"), arg("xy")))
      .def("to_pixel", &PxMmStrategy::to_pixel, (arg("panel"), arg("xy")))
      .def("name", &PxMmStrategy::name)
      .def("__str__", &PxMmStrategy::strategy_name)
      .def("__eq__", &PxMmStrategy::operator==)
      .def("__ne__", &PxMmStrategy::operator!=);

    class_<SimplePxMmStrategy, bases<PxMmStrategy> >("SimplePxMmStrategy")
      .def_pickle(PxMmStrategyPickleSuite());

    class_<ParallaxCorrectedPxMmStrategy, bases<SimplePxMmStrategy> >(
      "ParallaxCorrectedPxMmStrategy", no_init)
      .def(init<double, double>((arg("mu"), arg("t0"))))
      .def("mu", &ParallaxCorrectedPxMmStrategy::mu)
      .def("t0", &ParallaxCorrectedPxMmStrategy::t0)
      .def("__eq__", &ParallaxCorrectedPxMmStrategy::operator==)
      .def("__ne__", &ParallaxCorrectedPxMmStrategy::operator!=)
      .def_pickle(ParallaxCorrectedPxMmStrategyPickleSuite());

    class_<OffsetPxMmStrategy, bases<PxMmStrategy> >("OffsetPxMmStrategy", no_init)
      .def(
        "__init__",
        make_constructor(
          &OffsetPxMmStrategy_init, default_call_policies(), ((arg("dx"), arg("dy")))))
      .def("dx", &OffsetPxMmStrategy::dx)
      .def("dy", &OffsetPxMmStrategy::dy)
      .def_pickle(OffsetPxMmStrategyPickleSuite());

    class_<OffsetParallaxCorrectedPxMmStrategy, bases<ParallaxCorrectedPxMmStrategy> >(
      "OffsetParallaxCorrectedPxMmStrategy", no_init)
      .def("__init__",
           make_constructor(&OffsetParallaxCorrectedPxMmStrategy_init,
                            default_call_policies(),
                            ((arg("mu"), arg("t0"), arg("dx"), arg("dy")))))
      .def("dx", &OffsetParallaxCorrectedPxMmStrategy::dx)
      .def("dy", &OffsetParallaxCorrectedPxMmStrategy::dy)
      .def_pickle(OffsetParallaxCorrectedPxMmStrategyPickleSuite());

    class_<Optics>("Optics", no_init)
      .def(init<vec2<double>, double, vec2<double>, double, double, vec2<double> >(
        (arg("axis"),
         arg("clip_radius"),
         arg("elliptical") = vec2<double>(0, 0),
         arg("radial") = 0,
         arg("spiral") = 0,
         arg("parabolic") = vec2<double>(0, 0))))
      .def("axis", &Optics::axis)
      .def("clip_radius", &Optics::clip_radius)
      .def("elliptical", &Optics::elliptical)
      .def("radial", &Optics::radial)
      .def("spiral", &Optics::spiral)
      .def("parabolic", &Optics::parabolic)
      .def("correction", &Optics_correction_array, (arg("q")))
      .def("correction", &Optics::correction, (arg("q")))
      .def("__str__", &Optics::to_string)
      .def_pickle(OpticsPickleSuite());

    class_<OpticsPxMmStrategy, bases<SimplePxMmStrategy> >("OpticsPxMmStrategy",
                                                           no_init)
      .def(init<const Optics&>((arg("optics"))))
      .def("optics", &OpticsPxMmStrategy::optics)
      .def(
        "correction", &OpticsPxMmStrategy_correction_array, (arg("panel"), arg("mm")))
      .def("correction", &OpticsPxMmStrategy_correction, (arg("panel"), arg("mm")))
      .def_pickle(OpticsPxMmStrategyPickleSuite());

    register_ptr_to_python<std::shared_ptr<PxMmStrategy> >();
    register_ptr_to_python<std::shared_ptr<SimplePxMmStrategy> >();
    register_ptr_to_python<std::shared_ptr<ParallaxCorrectedPxMmStrategy> >();
    register_ptr_to_python<std::shared_ptr<OffsetPxMmStrategy> >();
    register_ptr_to_python<std::shared_ptr<OffsetParallaxCorrectedPxMmStrategy> >();
    register_ptr_to_python<std::shared_ptr<OpticsPxMmStrategy> >();
  }

}}}  // namespace dxtbx::model::boost_python
