"""Download the SWOT Level-2 KaRIn Low Rate SSH Expert files (version D, PGD0) of pass 007 for the
1-day CalVal cycles from the AVISO+ THREDDS server. The native inverted-barometer correction
(variable inv_bar_cor) used as the reference in Section 3.2 and Fig. 3 is read from these files.
Requires an AVISO+ account."""
import os
import re
import time
import logging
import requests
from pathlib import Path
from requests.auth import HTTPBasicAuth

# Configuration
BASE_URL = "https://tds-odatis.aviso.altimetry.fr/thredds"
CATALOG_BASE = f"{BASE_URL}/catalog/dataset-l2-swot-karin-lr-ssh-validated/PGD0/Expert"
FILE_SERVER_BASE = f"{BASE_URL}/fileServer"
# AVISO+ credentials: each user must add their own AVISO+ username and password here,
# or set them in the environment variables AVISO_USER and AVISO_PASS.
# Do not commit real credentials to the repository.
USER = os.environ.get("AVISO_USER", "")  # <-- add your AVISO+ username
PASS = os.environ.get("AVISO_PASS", "")  # <-- add your AVISO+ password
OUTPUT_DIR = "007"
CYCLES = range(473, 579)
TRACE = "007"

# Setup Logging
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s - %(levelname)s - %(message)s",
    handlers=[logging.FileHandler("download_swot.log"), logging.StreamHandler()],
)
logger = logging.getLogger()


class Watchdog:
    def __init__(self):
        self.last_activity = time.time()

    def pet(self, message):
        self.last_activity = time.time()
        logger.info(f"WATCHDOG: Alive - {message}")


def download_file(session, url, output_path):
    try:
        with session.get(url, stream=True, timeout=60) as r:
            r.raise_for_status()
            with open(output_path, "wb") as f:
                for chunk in r.iter_content(chunk_size=8192):
                    f.write(chunk)
        return True
    except Exception as e:
        logger.error(f"Failed to download {url}: {e}")
        # Clean up partial file
        if os.path.exists(output_path):
            os.remove(output_path)
        return False


def main():
    # Create output directory
    Path(OUTPUT_DIR).mkdir(parents=True, exist_ok=True)

    if not USER or not PASS:
        raise SystemExit("Add your AVISO+ credentials (USER/PASS or AVISO_USER/AVISO_PASS) before running.")

    # Authenticated Session
    session = requests.Session()
    session.auth = HTTPBasicAuth(USER, PASS)

    watchdog = Watchdog()
    watchdog.pet("Starting download process")

    for cycle in CYCLES:
        cycle_str = f"{cycle:03d}"
        logger.info(f"Scanning Cycle {cycle_str}...")

        # 1. Fetch Catalog for Cycle
        catalog_url = f"{CATALOG_BASE}/cycle_{cycle_str}/catalog.html"
        try:
            r = session.get(catalog_url, timeout=30)
            if r.status_code == 404:
                logger.warning(f"Catalog for cycle {cycle_str} not found. Skipping.")
                continue
            r.raise_for_status()
        except Exception as e:
            logger.error(f"Error fetching catalog {catalog_url}: {e}")
            continue

        # 2. Find Trace 007 File
        # Pattern: SWOT_L2_LR_SSH_Expert_{cycle}_{trace}_... .nc
        # Looking for href links or dataset IDs in the HTML
        # In the HTML example: ?dataset=dataset-l2-swot-karin-lr-ssh-validated/PGD0/Expert/cycle_473/SWOT_L2_LR_SSH_Expert_473_007_...nc

        pattern = re.compile(rf"dataset=([^\"\'\s]+{cycle_str}_{TRACE}_[^\"\'\s]+\.nc)")
        matches = pattern.findall(r.text)

        if matches:
            # Sort matches to ensure we pick the "latest" version if multiple exist (e.g. _02 over _01)
            # The filenames usually end with _01.nc or _02.nc so sorting works.
            matches.sort(reverse=True)
            dataset_id = matches[0]
            if len(matches) > 1:
                logger.info(
                    f"Found multiple versions for cycle {cycle_str}, picking latest: {dataset_id}"
                )

            filename = dataset_id.split("/")[-1]
            download_url = f"{FILE_SERVER_BASE}/{dataset_id}"

            # TDS sometimes repeats the root in the dataset ID depending on config, but usually
            # dataset ID matches the path needed for fileServer.
            # From catalog chunk: dataset=dataset-l2-swot-karin-lr-ssh-validated/...
            # So FILE_SERVER_BASE + / + dataset_path should work.

            # However, check if dataset_id starts with a slash
            if not dataset_id.startswith("/"):
                download_url = f"{FILE_SERVER_BASE}/{dataset_id}"
            else:
                download_url = f"{FILE_SERVER_BASE}{dataset_id}"

            local_path = os.path.join(OUTPUT_DIR, filename)

            if os.path.exists(local_path):
                watchdog.pet(f"File {filename} already exists. Skipping.")
                continue

            logger.info(f"Found trace {TRACE} in cycle {cycle_str}: {filename}")
            logger.info(f"Downloading from {download_url}...")

            # Retry logic
            success = False
            for attempt in range(3):
                if download_file(session, download_url, local_path):
                    watchdog.pet(f"Successfully downloaded {filename}")
                    success = True
                    break
                else:
                    logger.warning(f"Attempt {attempt+1} failed. Retrying...")
                    time.sleep(5)

            if not success:
                logger.error(f"Failed to download {filename} after 3 attempts.")
        else:
            logger.info(f"Trace {TRACE} not found in cycle {cycle_str}.")
            # Still pet to indicate we processed the cycle successfully even if empty
            watchdog.pet(f"Checked cycle {cycle_str}, no trace {TRACE} found")

        # Be nice to the server
        time.sleep(1)


if __name__ == "__main__":
    main()
