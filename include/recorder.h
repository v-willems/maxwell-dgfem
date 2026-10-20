#include "state_view.h"

class Recorder {
public:
  virtual void record(StateView);
  virtual ~Recorder() {};
};
