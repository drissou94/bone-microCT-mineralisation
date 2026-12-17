"""Read single members of a large remote ZIP using HTTP range requests,
without downloading the whole archive."""
import io, sys, time, zipfile, urllib.request


class HTTPRangeFile(io.RawIOBase):
    def __init__(self, url):
        self.url, self.pos = url, 0
        req = urllib.request.Request(url, method="HEAD")
        with urllib.request.urlopen(req) as r:
            self.size = int(r.headers["Content-Length"])
            assert r.headers.get("Accept-Ranges", "bytes") == "bytes"

    def seekable(self): return True
    def readable(self): return True
    def tell(self): return self.pos

    def seek(self, offset, whence=0):
        self.pos = {0: offset, 1: self.pos + offset, 2: self.size + offset}[whence]
        return self.pos

    def read(self, n=-1):
        if n < 0 or self.pos + n > self.size:
            n = self.size - self.pos
        if n <= 0:
            return b""
        req = urllib.request.Request(self.url, headers={"Range": f"bytes={self.pos}-{self.pos + n - 1}"})
        for attempt in range(6):  # network hiccups on long downloads
            try:
                with urllib.request.urlopen(req, timeout=120) as r:
                    data = r.read()
                if len(data) == n:
                    break
            except OSError:
                pass
            time.sleep(5 * (attempt + 1))
        else:
            raise IOError(f"range read failed at {self.pos}")
        self.pos += len(data)
        return data

    def readinto(self, b):
        data = self.read(len(b)); b[:len(data)] = data
        return len(data)


def open_remote_zip(url):
    return zipfile.ZipFile(io.BufferedReader(HTTPRangeFile(url), buffer_size=16 << 20))


if __name__ == "__main__":
    z = open_remote_zip(sys.argv[1])
    for i in z.infolist():
        print(f"{i.file_size/1e6:10.1f} MB  {i.compress_size/1e6:10.1f} MB  {i.filename}")
