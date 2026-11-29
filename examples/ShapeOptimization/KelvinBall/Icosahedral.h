// Distributed under the Boost Software License, Version 1.0.
#ifndef KELVIN_BALL_ICOSAHEDRAL_H
#define KELVIN_BALL_ICOSAHEDRAL_H
#include "Common.h"
namespace KelvinBall::Icosahedral
{
  inline const Real phi = (1 + std::sqrt(Real(5))) / 2;
  // One face has vertices (0,+/-1,phi) and (phi,0,1).
  inline const Math::SpatialPoint a = Math::SpatialPoint{0, 1, phi}.normalized();
  inline const Math::SpatialPoint b{0, -a(1), a(2)};
  inline const Math::SpatialPoint f = Math::SpatialPoint{phi, 0, 2*phi+1}.normalized();
  inline const Math::SpatialPoint e{0, 0, 1};
  const std::vector<Math::SpatialMatrix<Real>>& rotations();
  Real harmonic(const Math::SpatialPoint& unit);
}
#endif
