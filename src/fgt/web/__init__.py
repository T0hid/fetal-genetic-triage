"""Web product: a local HTTP API plus a static clinician UI.

    fgt-web                      # http://127.0.0.1:8000
    uvicorn fgt.web.app:app      # same, with uvicorn options

Configuration is by environment variable only (see fgt.web.config).
"""
