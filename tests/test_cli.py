"""Tests of the natucpp command. Usage: python3 tests/test_cli.py path/to/natucpp"""
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

BINARY = str(Path(sys.argv.pop(1)).resolve())
SOURCE = Path(__file__).resolve().parent / "data" / "run_unseen.csv"
OK = ["-", "--volume", "400", "--adult"]


def run(args, text=""):
    data = text if isinstance(text, bytes) else text.encode()
    r = subprocess.run([BINARY, *args], input=data, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    return r.returncode, r.stdout.decode(), r.stderr.decode()


def sample(rows):
    return "\n".join(SOURCE.read_text().splitlines()[:rows + 1]) + "\n"


def set_cell(text, row, column, value):
    lines = text.splitlines()
    cells = lines[row].split(",")
    cells[column] = value
    lines[row] = ",".join(cells)
    return "\n".join(lines) + "\n"


class CommandLine(unittest.TestCase):
    def good(self, args, text=""):
        code, out, err = run(args, text)
        self.assertEqual((code, err), (0, ""))
        return out

    def bad(self, reason, args, text=""):
        code, out, err = run(args, text)
        self.assertEqual((code, out), (2, ""), err)
        self.assertTrue(err.startswith("natucpp: "), err)
        self.assertIn(reason, err)

    def test_output_format(self):
        lines = self.good([str(SOURCE), "--volume", "400", "--adult"]).split("\n")
        self.assertEqual((len(lines), lines[-1]), (113, ""))
        self.assertTrue(lines[0].startswith("t,T1_x_mm,T1_y_mm") and lines[0].endswith(",B3_z_mm"))
        self.assertTrue(lines[1].startswith("0,") and lines[2].startswith("0.00600600601,"))
        self.assertTrue(all(len(x.split(",")) == 58 for x in lines[:-1]))

    def test_accepted_variations_of_the_input(self):
        text = sample(10)
        want = self.good(OK, text)
        lines = text.splitlines()
        variations = {
            "bom": "\ufeff" + text,
            "crlf": text.replace("\n", "\r\n"),
            "empty lines": "\n" + text.replace("\n", "\n\n"),
            "no final newline": text[:-1],
            "spaces": lines[0] + "\n" + "\n".join(x.replace(",", " , ") for x in lines[1:]),
            "quotes": "\n".join(",".join(f'"{c}"' for c in x.split(",")) for x in lines),
            "reversed columns": "\n".join(",".join(x.split(",")[::-1]) for x in lines),
            "extra values": lines[0] + "\n" + "\n".join(x + ",1,2" for x in lines[1:]),
        }
        for label, changed in variations.items():
            with self.subTest(label):
                self.assertEqual(self.good(OK, changed), want)
        self.assertEqual(self.good(["-", "--volume=400", "--adult"], text), want)

    def test_rejected_input(self):
        text = sample(10)
        self.bad("row 4: no value", OK, "\n".join(x.rsplit(",", 1)[0] if i == 4 else x for i, x in enumerate(text.splitlines())))
        self.bad("row 4: t must increase", OK, set_cell(text, 4, 0, "0"))
        for value in ("nan", "inf", "abc", "1_0", "0x10", "", "1e999"):
            self.bad("row 5", OK, set_cell(text, 5, 1, value))
        self.bad("row 3: the result is not finite", OK, set_cell(text, 3, 1, "1e200"))
        self.bad("row 10: dt", OK, set_cell(text, 10, 0, "4000"))
        self.bad("missing p", OK, text.replace(",p\n", ",q\n", 1))
        self.bad("two rows", OK, sample(1))
        self.bad("missing t,", OK, "")

    def test_rejected_arguments(self):
        text = sample(5)
        self.bad("--adult", OK[:-1], text)
        self.bad("450", ["-", "--volume", "450", "--adult"], text)
        self.bad("--volume", ["-", "--adult"], text)
        self.bad("softness", OK + ["--softness", "nan"], text)
        self.bad("damping", OK + ["--damping", "0.1"], text)
        self.bad("--vol", ["-", "--vol", "400", "--adult"], text)
        self.bad("4_00", ["-", "--volume", "4_00", "--adult"], text)
        self.bad("--side", OK + ["--side", "left"], text)
        self.bad("corset", OK + ["--condition", "corset"], text)
        self.bad("twice", OK + ["--adult"], text)
        self.bad("needs a value", OK + ["-o"], text)
        self.bad("missing.csv", ["missing.csv", "--volume", "400", "--adult"])

    def test_output_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp, "out.csv")
            self.assertEqual(self.good(OK + ["-o", str(out)], sample(20)), "")
            self.assertEqual(out.read_bytes().decode(), self.good(OK, sample(20)))
            out.write_text("keep me")
            self.bad("two rows", OK + ["-o", str(out)], sample(1))
            self.assertEqual(out.read_text(), "keep me")
            self.bad("x.csv", OK + ["-o", str(Path(tmp, "no", "x.csv"))], sample(5))

    @unittest.skipIf(sys.platform == "win32", "POSIX pipes")
    def test_closed_pipe_is_not_an_error(self):
        head, row = sample(1).splitlines()
        text = head + "\n" + "".join(f"{i / 100},{row.split(',', 1)[1]}\n" for i in range(5000))
        p = subprocess.Popen([BINARY, *OK], stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        p.stdout.close()
        p.stdin.write(text.encode())
        p.stdin.close()
        err = p.stderr.read()
        p.stderr.close()
        self.assertEqual((p.wait(), err), (0, b""))


if __name__ == "__main__":
    unittest.main()
