# breedR on Linux

Two things can get in the way of the BLUPF90 programs on Linux: the UGA server leaves out a certificate that the download needs, and most binaries need the Intel MKL runtime to start.

## Downloads from UGA fail (TLS)

Without help, downloads from nce.ads.uga.edu fail on Linux with an SSL certificate error, such as `status was 'SSL peer certificate or SSH remote key was not OK'`. This affects the download during package installation, and `install_progsf90()`, `install_genomic_programs()` and `install_renumf90()`. breedR now works around it (below), so on most systems you need do nothing. Windows is not affected. macOS is untested. Progress is tracked in [#116](https://github.com/blaiseratcliffe/breedR/issues/116).

The server sends only its own certificate, without the intermediate certificate that links it to a trusted root. Browsers and Windows fetch a missing intermediate themselves. OpenSSL-based clients on Linux, R's `download.file()` among them, do not, so they cannot verify the chain. The chain as checked on 2026-12-14:

```
nce.ads.uga.edu                                  (expires 2027-05-28)
  issued by: SSL.com TLS Issuing RSA CA R1       (not sent by the server)
  issued by: SSL.com TLS RSA Root CA 2022        (in Mozilla's root store)
```

breedR ships a copy of `SSL.com TLS Issuing RSA CA R1`. When a download fails with a certificate error, breedR retries it once with a temporary CA bundle made of your system's bundle (or the one `CURL_CA_BUNDLE` names) and that intermediate, but only if the bundle already contains `SSL.com TLS RSA Root CA 2022`. So the retry trusts nothing your system does not already trust, and the host name is still checked. The temporary bundle is used for that one download and then removed; your trust store and `CURL_CA_BUNDLE` are left as they were. breedR looks for the system bundle at `/etc/ssl/certs/ca-certificates.crt`, `/etc/pki/tls/certs/ca-bundle.crt`, `/etc/ssl/ca-bundle.pem` and `/etc/ssl/cert.pem`.

If the download still fails, the warning points to this page. That happens if your system does not trust SSL.com's root, if it keeps its bundle elsewhere, or if UGA has changed certificate authority since this version of breedR. The manual fix is then to fetch the intermediate that the server's certificate names, check that it chains to a root your system already trusts, and give it to R. A checked intermediate adds no trust of its own: it is accepted only because a root you already trust signed it. The steps below were checked on Ubuntu 24.04 with R 4.5.3. They need `openssl` (1.1.1 or later) and `curl`.

```sh
host=nce.ads.uga.edu
d=$(mktemp -d)
openssl s_client -connect "$host:443" -servername "$host" </dev/null 2>/dev/null |
  openssl x509 -out "$d/server.pem"
issuer=$(openssl x509 -in "$d/server.pem" -noout -ext authorityInfoAccess |
  sed -n 's/^ *CA Issuers - URI:\(.*\)$/\1/p' | head -n 1)
echo "$issuer"
curl -fsSL "$issuer" -o "$d/issuer.der"
openssl x509 -inform DER -in "$d/issuer.der" -out "$d/uga-issuer.pem"
openssl verify -CAfile /etc/ssl/certs/ca-certificates.crt "$d/uga-issuer.pem"
```

The last command must print `OK`. If it does not, stop: the intermediate does not chain to a root your system trusts, and adding it would be a security decision, not a fix. `/etc/ssl/certs/ca-certificates.crt` is the system bundle on Debian and Ubuntu. Other distributions keep it elsewhere, for example `/etc/pki/tls/certs/ca-bundle.crt` on Fedora and RHEL.

Then add the intermediate in one of two ways.

For R only, without root: make a bundle of the system roots and the intermediate, and point `CURL_CA_BUNDLE` at it for the session that downloads.

```sh
mkdir -p ~/.local/share/breedR
cat /etc/ssl/certs/ca-certificates.crt "$d/uga-issuer.pem" > ~/.local/share/breedR/ca-bundle.pem
CURL_CA_BUNDLE=~/.local/share/breedR/ca-bundle.pem R CMD INSTALL breedR
```

or, in a running R session, `Sys.setenv(CURL_CA_BUNDLE = path.expand("~/.local/share/breedR/ca-bundle.pem"))` before `install_progsf90()`. The bundle is a copy of the system roots as they are today, so set the variable only for downloads from UGA, not for good.

For the whole system, with root (Debian and Ubuntu; the file name must end in `.crt`):

```sh
sudo cp "$d/uga-issuer.pem" /usr/local/share/ca-certificates/uga-issuer.crt
sudo update-ca-certificates
```

On Fedora and RHEL the equivalent is to copy it to `/etc/pki/ca-trust/source/anchors/` and run `sudo update-ca-trust`.

The intermediate is valid until 2032, but UGA may change certificate authority when it renews the server's certificate. If the error comes back, run the steps again. If `curl -fsS -o /dev/null https://nce.ads.uga.edu/` succeeds on a system you have not changed, the server sends the full chain and none of this is needed.

Earlier versions of this page suggested trusting `InCommon RSA Server CA 2` (the intermediate before October 2026), then advised against any fix while the chain ended at `emSign Root TLS CA - G1`, a root that is not in Mozilla's store (October to November 2026). Neither applies to the current certificate.

To install breedR without trying the download, set `BREEDR_SKIP_INSTALL_BINARIES=true` in the environment of `R CMD INSTALL`. The binaries can then be installed later with `install_progsf90()`.

## Intel MKL and OpenMP libraries

Most of the BLUPF90+ binaries (all but renumf90 and postgibbsf90) are linked against Intel MKL and the Intel OpenMP runtime, and will not start without them:

```
error while loading shared libraries: libmkl_intel_lp64.so.2
```

Intel's PyPI wheels provide the libraries (`libmkl_intel_lp64.so.2`, `libmkl_intel_thread.so.2`, `libmkl_core.so.2` and `libiomp5.so`):

```sh
python3 -m pip download --no-deps --only-binary=:all: --dest wheels \
  mkl==2024.2.2 intel-openmp==2024.2.1
mkdir -p ~/mkl && for w in wheels/*.whl; do
  unzip -q -j -o "$w" '*.data/data/lib/*' -d ~/mkl
done
export LD_LIBRARY_PATH=~/mkl${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}   # before starting R
```

Back to the [README](../README.md).
