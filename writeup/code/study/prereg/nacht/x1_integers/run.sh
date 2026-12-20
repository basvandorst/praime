#!/bin/bash
ulimit -v 700000
exec "$@"
