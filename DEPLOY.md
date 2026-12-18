# Production deployment

This guide deploys the FastAPI app behind Caddy, which obtains and renews the
HTTPS certificate. Do not deploy until the privacy and terms pages have been
reviewed and the access-log retention period is confirmed with your host.

## Requirements

- A Linux server with Docker Engine and the Docker Compose plugin.
- A custom domain with DNS `A`/`AAAA` records pointing to the server. Remove an
  `AAAA` record if the server is not reachable over IPv6.
- Inbound TCP ports 80 and 443 (and UDP 443 for HTTP/3) allowed by the host
  firewall. Do not expose port 8000 publicly.
- Legal operator/contact details, a real log-retention period, and independent
  review of the legal pages for the jurisdictions where you operate.

## Configure and start

From the project directory on the server:

```sh
cp .env.example .env
```

Edit `.env` and set `DOMAIN` to the hostname users will visit. Keep the
environment-variable values consistent with the legal pages. The optional
Anthropic API key should remain empty unless you intentionally enable that
feature and have reviewed its data-sharing terms.

Check the Compose configuration and start the services:

```sh
docker compose config --quiet
docker compose up --build -d
docker compose ps
docker compose logs --tail=100 app caddy
```

Caddy needs working DNS and reachable ports 80/443 to issue a certificate.
The app is internal to the Compose network; Caddy is the only service with
public ports. The supplied app container runs one worker so the in-memory
rate/concurrency limits apply consistently within that container.

## Verify before launch

From a machine with Python and network access to the site:

```sh
python check_launch.py --domain your-domain.com
```

The checker must end with `READY TO LAUNCH`. Then open the HTTPS site in a
browser, open Developer Tools (`F12`), and verify that the Console has no
messages beginning with `Refused to`. Check the privacy and terms pages
manually as well. If a check fails, do not announce the service as ready.

## Operations

```sh
docker compose logs -f
docker compose restart
docker compose down
```

`docker compose down` stops and removes the containers but preserves Caddy's
certificate/configuration volumes. Confirm your host's container-log rotation
and retention settings; do not publish a privacy retention period until those
settings are known. Back up `.env` securely and never commit it.
