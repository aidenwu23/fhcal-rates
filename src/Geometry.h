#pragma once

#include "CellID.h"

#include <DDRec/CellIDPositionConverter.h>

namespace rates {

struct Position {
  double x_mm;
  double y_mm;
};

class Geometry {
 public:
  Geometry();
  Position position(CellID cell) const;
  Position chipCenter(CellID chip) const;

 private:
  dd4hep::rec::CellIDPositionConverter converter;
};

}  // namespace rates
