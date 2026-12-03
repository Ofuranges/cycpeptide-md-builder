"""Deployment and session helpers for the password-free website."""
import hashlib
import ipaddress
import os
import re
import secrets
import socket
import subprocess
import sys
from http.cookies import CookieError, SimpleCookie
from urllib.parse import urlsplit


def lan_ip(value):
    try:
        addr = ipaddress.IPv4Address(value)
    except ValueError:
        return False
    return any(addr in ipaddress.ip_network(net) for net in ("10.0.0.0/8", "172.16.0.0/12", "192.168.0.0/16"))


def bind_host(origin, port):
    if not origin:
        return "127.0.0.1"
    url = urlsplit(origin)
    if url.scheme == "http" and lan_ip(url.hostname) and origin == f"http://{url.hostname}:{port}":
        return url.hostname
    if re.fullmatch(r"https://[a-z0-9]+(?:[a-z0-9-]*[a-z0-9])?(?:\.[a-z0-9]+(?:[a-z0-9-]*[a-z0-9])?)+", origin):
        return "127.0.0.1"
    raise ValueError("Use a private LAN IPv4 address or a dedicated https://domain (no path or port).")


def select_origin(arg, port):
    if not arg:
        ssh = os.environ.get("SSH_CONNECTION", "").split()
        if len(ssh) == 4 and not lan_ip(ssh[2]):
            raise ValueError("SSH is not using a private IPv4 interface. Specify your workstation's LAN IPv4, or an administrator-provided https://domain.")
        arg = ssh[2] if len(ssh) == 4 and lan_ip(ssh[2]) else ""
        if not arg:
            values = subprocess.run(["hostname", "-I"], capture_output=True, text=True).stdout.split()
            ips = sorted({v for v in values if lan_ip(v)})
            if len(ips) != 1:
                raise ValueError(f"Specify the workstation's LAN IPv4 explicitly; detected: {', '.join(ips) or 'none'}")
            arg = ips[0]
    origin = arg if arg.startswith("https://") else f"http://{arg}:{port}"
    host = bind_host(origin, port)
    # Fail before changing service configuration if the address is not local.
    with socket.socket() as s:
        s.bind((host, 0))
    return origin


COOKIE = "pmd_visitor"


def session_key(header):
    try:
        cookie = SimpleCookie(header or "").get(COOKIE)
    except CookieError:
        return None
    if cookie and re.fullmatch(r"[a-f0-9]{64}", cookie.value):
        return hashlib.sha256(cookie.value.encode("ascii")).hexdigest()
    return None


def new_cookie(secure):
    return (f"{COOKIE}={secrets.token_hex(32)}; Path=/; HttpOnly; SameSite=Strict; Max-Age=604800"
            + ("; Secure" if secure else ""))


if __name__ == "__main__":
    try:
        print(select_origin(sys.argv[1], int(sys.argv[2])))
    except (OSError, ValueError) as exc:
        sys.exit(str(exc))
