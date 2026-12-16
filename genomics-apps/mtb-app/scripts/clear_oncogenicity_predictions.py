"""Delete the oncogenicity predictions the MTB app has stored on the clinical FHIR server.

The app stores each computed prediction in the patient's clinical record and reuses it. Before showing a
stored prediction, the app checks the predictor's released version and computes the prediction again if its
major.minor version is older, so a predictor release needs no clearing. Run this by hand to tidy up old
versions, or when you want predictions recomputed against current knowledge within one version, for example
when the predictor's live sources (VEP, ClinVar and others) may have changed. Each prediction is then
recomputed the next time someone views it.

Structural variant predictions (one Observation per gene shown) are found and deleted the same way.

Run from the mtb-app folder:
    python scripts/clear_oncogenicity_predictions.py --dry-run      # list what would be deleted
    python scripts/clear_oncogenicity_predictions.py --mrn L2345    # one patient
    python scripts/clear_oncogenicity_predictions.py --older-than 2.0   # predictions from before version 2.0
    python scripts/clear_oncogenicity_predictions.py                # every patient

Asks for confirmation before deleting. Uses only the Python standard library.
"""

import argparse
import json
import re
import sys
import urllib.error
import urllib.parse
import urllib.request

FHIR_BASE_URL = "https://hapi.fhir.org/baseR4"
CODE_SYSTEM = "https://oncogenicity-predictor.example/fhir/CodeSystem/temp-codes"
CODE = "oncogenicity-prediction"
SV_CODE = "sv-oncogenicity-prediction"  # structural variant predictions
SUBMITTED_VARIANT_URL = "https://oncogenicity-predictor.example/fhir/StructureDefinition/submitted-variant"
TUMOR_TYPE_URL = "https://oncogenicity-predictor.example/fhir/StructureDefinition/tumor-type"
# Where the app recorded the tumor type on predictions stored before predictor v2
LEGACY_TUMOR_TYPE_URL = "http://elimu.io/fhir/StructureDefinition/oncogenicity-tumor-type"
# The app's ids: mtb-<mrn in lower case>-onco-<16 hex characters>
ID_PATTERN = re.compile(r"^mtb-(.+)-onco-[0-9a-f]{16}$")


def request_json(url, method="GET"):
    request = urllib.request.Request(url, method=method, headers={"Accept": "application/fhir+json"})
    with urllib.request.urlopen(request, timeout=60) as response:
        body = response.read()
    return json.loads(body) if body else None


def search_all(resource_type, codes):
    """Every resource of the type with one of the codes, following the search's pages."""
    query = urllib.parse.urlencode({"code": ",".join(f"{CODE_SYSTEM}|{code}" for code in codes), "_count": "200"})
    url = f"{FHIR_BASE_URL}/{resource_type}?{query}"
    found = []
    while url:
        bundle = request_json(url)
        found.extend(entry["resource"] for entry in bundle.get("entry", []) if "resource" in entry)
        url = next((link["url"] for link in bundle.get("link", []) if link.get("relation") == "next"), None)
    return found


def find_stored_predictions():
    """Every stored prediction Observation (simple and structural variant)."""
    return search_all("Observation", [CODE, SV_CODE])


def has_code(resource, codes):
    return any(
        coding.get("system") == CODE_SYSTEM and coding.get("code") in codes
        for coding in resource.get("code", {}).get("coding", [])
    )


def is_stored_prediction(resource):
    """Checked again for each match, so nothing but the app's stored predictions is ever deleted."""
    return (
        resource.get("resourceType") == "Observation"
        and has_code(resource, {CODE, SV_CODE})
        and ID_PATTERN.match(resource.get("id", ""))
    )



def extension_value(resource, url):
    return next((ext.get("valueString") for ext in resource.get("extension", []) if ext.get("url") == url), None)


def predictor_version(resource):
    """From method.coding[0].version; predictions from v1 have none."""
    codings = resource.get("method", {}).get("coding") or [{}]
    return codings[0].get("version") or "1.0.0"


def major_minor(version):
    """(major, minor) of a version such as 2.0.0 or 2.1; raises ValueError if it isn't one."""
    parts = version.split("-")[0].split(".")
    return int(parts[0]), int(parts[1]) if len(parts) > 1 else 0


def describe(resource):
    variant = extension_value(resource, SUBMITTED_VARIANT_URL) or "?"
    tumor_type = (
        extension_value(resource, TUMOR_TYPE_URL) or extension_value(resource, LEGACY_TUMOR_TYPE_URL) or "no tumor type"
    )
    codings = resource.get("method", {}).get("coding") or [{}]
    version = codings[0].get("version") or "1"
    return f"{resource['id']}  {variant}  ({tumor_type}), v{version}, issued {resource.get('issued', '?')}"


def main():
    parser = argparse.ArgumentParser(description="Delete the MTB app's stored oncogenicity predictions.")
    parser.add_argument("--dry-run", action="store_true", help="list what would be deleted, and delete nothing")
    parser.add_argument("--mrn", help="only this patient's predictions")
    parser.add_argument(
        "--older-than", metavar="MAJOR.MINOR", help="only predictions made by a predictor version before this one"
    )
    args = parser.parse_args()
    try:
        older_than = major_minor(args.older_than) if args.older_than else None
    except ValueError:
        parser.error(f"--older-than: {args.older_than!r} isn't a version such as 2.0")

    try:
        predictions = [resource for resource in find_stored_predictions() if is_stored_prediction(resource)]
    except (urllib.error.URLError, ValueError) as error:
        sys.exit(f"Searching {FHIR_BASE_URL} failed: {error}")

    if args.mrn:
        prefix = f"mtb-{args.mrn.lower()}-onco-"
        predictions = [resource for resource in predictions if resource["id"].startswith(prefix)]

    if older_than:
        predictions = [resource for resource in predictions if major_minor(predictor_version(resource)) < older_than]

    scope = f"for MRN {args.mrn}" if args.mrn else "for all patients"
    if older_than:
        scope += f" from before version {args.older_than}"
    print(f"Found {len(predictions)} stored oncogenicity prediction(s) {scope}.")
    if not predictions:
        return
    if args.dry_run:
        for resource in sorted(predictions, key=lambda item: item["id"]):
            print(f"  {describe(resource)}")
        return

    if input(f"Delete {len(predictions)} prediction(s)? [y/N] ").strip().lower() != "y":
        print("Nothing deleted.")
        return

    deleted = failed = 0
    for resource in predictions:
        try:
            request_json(f"{FHIR_BASE_URL}/Observation/{resource['id']}", method="DELETE")
            deleted += 1
        except (urllib.error.URLError, ValueError) as error:
            failed += 1
            print(f"  Failed to delete {resource['id']}: {error}")
    print(f"Deleted {deleted}, failed {failed}.")


if __name__ == "__main__":
    main()
