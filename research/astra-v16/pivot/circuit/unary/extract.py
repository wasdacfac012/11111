from pathlib import Path
s=Path('../../bridge/bridge.cpp').read_text()
s=s[:s.index('double prices(bool update)')]
s=s.replace('#include "../../src/io.hpp"','#include "../../../src/io.hpp"')
Path('core.hpp').write_text(s+'}\n')
