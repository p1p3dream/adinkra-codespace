# Stonkbot connection recovery, September 12

## Verified connection

At approximately 08:28 UTC, this read-only command succeeded immediately:

```sh
ssh -o BatchMode=yes -o ConnectTimeout=5 brandon@192.168.68.71 'hostname; uptime'
```

The hostname was stonkbot. Direct LAN SSH used the existing authentication
and trusted host key. No keys, SSH configuration, Tailscale configuration, or
access policies were changed.

## What failed before that

Tailscale IPv6 SSH reached the host but required an interactive browser
authentication check. Two unanswered checks eventually expired. This did
not establish that all access to the workstation was blocked. The LAN route
had timed out in earlier work but had not been retried during those checks.

Targeted vector searches for stonkbot SSH authentication and prior connection
fixes recovered the historical LAN alternative. Retesting that route restored
access. Before declaring access blocked, freshly test the saved LAN route as
well as the Tailscale route. A stale network timeout is not a current result.

## Workload outcome

The scalar-source certificate queue had already completed successfully at
00:24:44 UTC. The access issue delayed retrieval and the next test, not that
queue. The GPU was idle when access returned. The three suites were retrieved
and the full eighteen-suite local audit passed before the next GPU job was
launched. No existing GPU workload was cancelled or duplicated.
