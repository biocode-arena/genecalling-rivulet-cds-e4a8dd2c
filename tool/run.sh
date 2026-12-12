#!/bin/sh
set -eu
case $0 in
  */*) dir=${0%/*} ;;
  *) dir=. ;;
esac
export OMP_WAIT_POLICY=PASSIVE
exec "$dir/rivulet" "$@"
