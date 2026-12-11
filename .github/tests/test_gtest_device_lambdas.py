import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from check_gtest_device_lambdas import violation_lines


class DeviceLambdaTests(unittest.TestCase):
    def test_test_macros_and_annotations(self):
        for macro in ("TEST", "TEST_F", "TEST_P", "TYPED_TEST", "TYPED_TEST_P"):
            for annotation in ("AMREX_GPU_DEVICE", "AMREX_GPU_HOST_DEVICE", "__device__", "__host__ __device__"):
                with self.subTest(macro=macro, annotation=annotation):
                    source = (f"{macro}(Suite,\n Case) {{\n"
                              "  if (ok) { ParallelFor(1, [=] /* capture */\n"
                              f"    {annotation} (int) {{ run(); }}); }}\n}}")
                    self.assertEqual(violation_lines(source), [4])

    def test_helpers_and_host_lambdas_are_allowed(self):
        source = """
void launch() { ParallelFor(1, [=] AMREX_GPU_DEVICE (int) { work(); }); }
TEST(Suite, Case) { auto host = []() { launch(); }; host(); }
void after() { auto device = [] __device__ () { return 1; }; }
"""
        self.assertEqual(violation_lines(source), [])

    def test_comments_literals_and_multiple_tests(self):
        source = r'''/* TEST(Fake, Case) { */
TEST /* comment */ (Real, First) {
  // } [] __device__ {
  char brace = '}'; const char* text = "escaped \" } [] AMREX_GPU_DEVICE";
  auto raw = R"msg(
  " } [] __device__ { TEST(Not, Code) {
)msg";
  auto a = [] AMREX_GPU_DEVICE () { return 1; };
}
void helper() { auto b = [] __device__ () { return 2; }; }
TEST(Real, Second) { auto c = [] AMREX_GPU_HOST_DEVICE () { return 3; }; }
'''
        self.assertEqual(violation_lines(source), [8, 11])

    def test_digit_separators_are_not_character_literals(self):
        source = "TEST(S, Case) { int n = 1'000; auto f = [] __device__ () { return 2'000; }; }"
        self.assertEqual(violation_lines(source), [1])

    def test_command_reports_file_and_line_and_fails(self):
        checker = Path(__file__).with_name("check_gtest_device_lambdas.py")
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "example.md").write_text("TEST(S, Bad) { [] __device__ () {}; }")
            header = root / "nested" / "test.H"
            header.parent.mkdir()
            header.write_text("void helper() { [] __device__ () {}; }\nTEST(S, OK) { helper(); }")
            command = [sys.executable, str(checker), str(root)]
            self.assertEqual(subprocess.run(command, capture_output=True).returncode, 0)

            header.write_text("TEST(S, Bad) {\n  [] __device__ () {};\n}")
            result = subprocess.run(command, capture_output=True, text=True)
            self.assertEqual(result.returncode, 1)
            self.assertIn(f"{header}:2:", result.stdout)
            self.assertIn("namespace-scope helper", result.stdout)


if __name__ == "__main__":
    unittest.main()
