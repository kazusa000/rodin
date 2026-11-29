// Distributed under the Boost Software License, Version 1.0.
#include "Icosahedral.h"

namespace KelvinBall::Icosahedral
{
  const std::vector<Math::SpatialMatrix<Real>>& rotations()
  {
    static const auto group = [] {
      std::vector<Math::SpatialMatrix<Real>> result(1, Math::SpatialMatrix<Real>(3,3));
      result.front().setIdentity();
      for (size_t i = 0; i < result.size(); ++i)
      {
        for (const auto& pair : RotationPairs)
        {
          const auto candidate = pair.rotation * result[i];
          if (std::none_of(result.begin(), result.end(), [&](const auto& known) {
                return (candidate - known).norm() < 1e-12;
              }))
            result.push_back(candidate);
          if (result.size() > 60)
            throw std::runtime_error("Icosahedral generators failed to close.");
        }
      }
      if (result.size() != 60)
        throw std::runtime_error("Incomplete icosahedral rotation group.");
      return result;
    }();
    return group;
  }

  Real harmonic(const Math::SpatialPoint& unit)
  {
    // The 15 positive H3 roots are unoriented normals through opposite edge midpoints.
    static const auto normals = [] {
      std::vector<Math::SpatialPoint> result;
      for (const auto& rotation : rotations())
      {
        const auto normal = rotation * e;
        if (std::none_of(result.begin(), result.end(), [&](const auto& v) {
              return std::abs(v.dot(normal)) > 1 - 1e-12;
            }))
          result.push_back(normal);
      }
      if (result.size() != 15)
        throw std::runtime_error("Wrong icosahedral mirror count.");
      return result;
    }();
    Real product = 1;
    for (const auto& n : normals)
      product *= n.dot(unit);
    // Maximum |product| on the spherical Coxeter triangle (face, vertex, edge).
    return product / Real(1.9922753838515533e-6);
  }
}
