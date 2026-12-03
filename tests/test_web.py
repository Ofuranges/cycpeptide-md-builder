import base64
import http.client
import json
from pathlib import Path
import tempfile
import threading
import unittest
from http.server import ThreadingHTTPServer
from unittest.mock import patch

import server


class QuietHandler(server.Handler):
    def log_message(self, *args):
        pass


class WebTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.httpd = ThreadingHTTPServer(("127.0.0.1", 0), QuietHandler)
        cls.httpd.expected_auth = b"Basic " + base64.b64encode(b"lab:test-only")
        cls.thread = threading.Thread(target=cls.httpd.serve_forever)
        cls.thread.start()

    @classmethod
    def tearDownClass(cls):
        cls.httpd.shutdown()
        cls.thread.join()
        cls.httpd.server_close()

    def request(self, method, path, body=None, auth=True, with_headers=False, **headers):
        if auth:
            headers["Authorization"] = self.httpd.expected_auth.decode()
        conn = http.client.HTTPConnection(*self.httpd.server_address, timeout=3)
        try:
            conn.request(method, path, body, headers)
            res = conn.getresponse()
            result = (res.status, res.read())
            return (*result, res.headers) if with_headers else result
        finally:
            conn.close()

    def test_auth_required_on_pages_downloads_and_builds(self):
        for method, path in (("GET", "/"), ("GET", "/api/resources"), ("GET", "/downloads/demo.zip"), ("POST", "/api/build")):
            self.assertEqual(self.request(method, path, auth=False)[0], 401)

    def test_frontend_and_viewers(self):
        for path in ("/", "/app.js", "/styles.css", "/vendor/ngl.js", "/vendor/3Dmol-min.js"):
            status, body = self.request("GET", path)
            self.assertEqual(status, 200, path)
            self.assertTrue(body)

    def test_resource_status(self):
        with patch.object(server, "ALLOW_SLURM", False):
            status, body = self.request("GET", "/api/resources")
        data = json.loads(body)
        self.assertEqual(status, 200)
        self.assertTrue(all(data["scripts"].values()))
        self.assertEqual(set(data["membrane_templates"]), {"dppg", "pope_popg_3_1"})
        self.assertFalse(data["slurm"]["enabled"])

    def test_cross_origin_build_rejected(self):
        self.assertEqual(self.request("POST", "/api/build", Origin="https://other.example")[0], 403)

    def test_server_only_configuration(self):
        files = dict.fromkeys(("linear_pdb", "cyclic_pdb"), ("demo.pdb", b""))
        with patch.object(server, "ALLOW_SLURM", False), patch.object(server, "ensure_resources") as check:
            for key in ("output_root", "gmx", "highfold_dir", "highfold_python", "run_md_after_build"):
                with self.assertRaises(ValueError, msg=key):
                    server.Handler.build_systems(None, {key: "1"}, files)
            check.assert_not_called()

    def test_link_browser_build_and_private_downloads(self):
        origin = "https://peptides.example.org"
        host = "peptides.example.org"
        def visit():
            status, _, headers = self.request("GET", "/", auth=False, Host=host, with_headers=True)
            self.assertEqual(status, 200)
            self.assertNotIn("WWW-Authenticate", headers)
            self.assertIn("Secure", headers["Set-Cookie"])
            return headers["Set-Cookie"].split(";")[0]

        def fake_builder(command, cwd, log_path):
            output = Path(command[command.index("--output") + 1])
            output.mkdir()
            (output / "step7_production.mdp").write_text("dt = 0.002\n")
            (output / "system_ions.gro").write_text("fixture\n0\n 1 1 1\n")

        with tempfile.TemporaryDirectory() as tmp, patch.object(server, "LINK_ORIGIN", origin), \
                patch.object(server, "STATE", Path(tmp)), patch.object(server, "DOWNLOADS", Path(tmp)/"downloads"), \
                patch.object(server, "DEFAULT_OUTPUT_ROOT", Path(tmp)/"jobs"), \
                patch.object(server, "ensure_resources", return_value="gmx"), \
                patch.object(server, "run_command", side_effect=fake_builder), \
                patch.object(server.shutil, "disk_usage") as usage:
            usage.return_value.free = 6 * 1024**3
            server.DEFAULT_OUTPUT_ROOT.mkdir()
            first, second = visit(), visit()
            self.assertNotEqual(first, second)
            status, raw = self.request("GET", "/api/resources", auth=False, Host=host)
            self.assertEqual(status, 200)
            self.assertFalse(json.loads(raw)["slurm"]["enabled"])
            self.assertNotIn("forcefield_path", json.loads(raw))
            hdr = {"Host": host, "Origin": origin, "Cookie": first, "Content-Type": "multipart/form-data; boundary=testboundary"}
            body = "".join('--testboundary\r\nContent-Disposition: form-data; '
                           f'name="{kind}_pdb"; filename="sample.pdb"\r\n\r\n'
                           'ATOM      1  CA  ALA A   1\r\n' for kind in ("linear", "cyclic")) + "--testboundary--\r\n"
            status, raw = self.request("POST", "/api/build", body=body, auth=False, **hdr)
            self.assertEqual(status, 200, raw)
            result = json.loads(raw)
            urls = [result["download_url"], result["system_previews"]["linear"]["url"],
                    result["system_previews"]["cyclic"]["source_gro_url"]]
            for url in urls:
                self.assertEqual(self.request("GET", url, auth=False, Host=host, Cookie=first)[0], 200)
                self.assertEqual(self.request("GET", url, auth=False, Host=host, Cookie=second)[0], 404)
                self.assertEqual(self.request("GET", url, auth=False, Host=host)[0], 404)
            with patch.object(server, "ALLOW_SLURM", True):
                fields = {"run_md_after_build":"1"}
                with self.assertRaisesRegex(ValueError, "Slurm"):
                    server.Handler.build_systems(None, fields, dict.fromkeys(("linear_pdb","cyclic_pdb"), ("x.pdb", b"")))
            self.assertEqual(self.request("POST", "/api/build", auth=False, Host=host, Cookie=first)[0], 403)

    def test_link_binding_policy(self):
        from link_access import bind_host
        self.assertEqual(bind_host("", 18765), "127.0.0.1")
        self.assertEqual(bind_host("http://192.168.1.20:18765", 18765), "192.168.1.20")
        self.assertEqual(bind_host("https://peptides.example.org", 18765), "127.0.0.1")
        with self.assertRaises(ValueError):
            bind_host("http://0.0.0.0:18765", 18765)


if __name__ == "__main__":
    unittest.main()
