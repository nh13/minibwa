#!/bin/sh
# usage: report-issue.sh TITLE BODY_FILE
# Keep one open issue called TITLE: file it, update it, or close it if BODY_FILE is empty.
set -eu
num=$(gh issue list --state open --search "$1 in:title" --json number,title \
        | jq -r --arg title "$1" '[.[] | select(.title == $title)][0].number // empty')
if [ -s "$2" ]; then
  if [ -n "$num" ]; then gh issue edit "$num" --body-file "$2"
  else gh issue create --title "$1" --body-file "$2"; fi
elif [ -n "$num" ]; then
  gh issue close "$num" --comment "Nothing left to report."
fi
