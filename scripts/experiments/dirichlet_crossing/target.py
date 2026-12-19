"""One common displacement target; no station data involved."""

import json
from run import require
from material_intervals import REF

P5 = json.loads(
    require(
        REF / "metrics.json",
        "c6a121c763e0617ee97f0910f9a5e1153793442dfc56f14214639b237c0d87f1",
    )
)["fem"][-1]
D = -2 * P5["energy"] / P5["area"]
