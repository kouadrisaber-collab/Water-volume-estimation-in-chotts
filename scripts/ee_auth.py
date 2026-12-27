"""Earth Engine authentication.

NO CREDENTIALS ARE STORED IN THIS REPOSITORY. Authenticate in one of two ways:

  1. Interactive (recommended for readers):
         earthengine authenticate
     then run the scripts normally.

  2. Service account (for batch runs):
         export EE_SERVICE_ACCOUNT_KEY=/path/to/your-key.json
     The key file must live outside this repository and must never be committed.

Only scripts 01 and 03 need Earth Engine. Scripts 04-08 run offline from the
deposited CSV files.
"""
import os, json, sys


def init():
    import ee
    key = os.environ.get("EE_SERVICE_ACCOUNT_KEY")
    if key:
        info = json.load(open(key))
        creds = ee.ServiceAccountCredentials(info["client_email"], key)
        ee.Initialize(creds, project=info.get("project_id"))
        print("Earth Engine initialised via service account")
    else:
        try:
            ee.Initialize()
            print("Earth Engine initialised via stored user credentials")
        except Exception as exc:
            sys.exit("Earth Engine is not authenticated. Run 'earthengine authenticate', "
                     f"or set EE_SERVICE_ACCOUNT_KEY. Original error: {exc}")
    return ee


if __name__ == "__main__":
    init()
