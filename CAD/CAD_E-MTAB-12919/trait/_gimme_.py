# -*- coding: UTF-8 -*-

import sciv
import pandas as pd


if __name__ == '__main__':
    print("run...")

    total_size = sciv.tl.request_post_data(
        "/detail/trait_info/trait_id_12398/hg38/finemap",
        {
            "page": 1,
            "size": 1,
            "order": 0
        }
    )["total"]
    request_ramipril_variant = sciv.tl.request_post_data(
        "/detail/trait_info/trait_id_12398/hg38/finemap",
        {
            "page": 1,
            "size": total_size,
            "order": 0
        }
    )["data"]
    ramipril_variant_info = pd.DataFrame(request_ramipril_variant)
