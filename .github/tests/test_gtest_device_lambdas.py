import unittest

from check_gtest_device_lambdas import violation_lines


class DeviceLambdaTest(unittest.TestCase):
    def test_flags_the_test_body_not_the_helper(self):
        for macro, device in (("TEST", "AMREX_GPU_DEVICE"), ("TEST_F", "AMREX_GPU_HOST_DEVICE"),
                              ("TEST_P", "__device__"), ("TYPED_TEST", "__host__ __device__"),
                              ("TYPED_TEST_P", "__device__")):
            with self.subTest(macro=macro):
                source = f'''void helper() {{ launch([=] {device} (int) {{}}); }}
{macro}(Suite, Bad) {{
    const char* brace = "}}"; // }} is not the end of the test
    if (ok) {{ launch([=] {device} (int) {{}}); }}
}}
TEST(Suite, Good) {{ helper(); }}'''
                self.assertEqual(violation_lines(source), [4])
