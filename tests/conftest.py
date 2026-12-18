"""Allow partial local runs while keeping the CI test suite mandatory."""

import pytest


def pytest_addoption(parser):
    parser.addoption("--fail-on-skip", action="store_true", help="Fail the suite if any test is skipped")


@pytest.hookimpl(trylast=True)
def pytest_sessionfinish(session, exitstatus):
    if exitstatus == pytest.ExitCode.OK and session.config.getoption("--fail-on-skip"):
        reporter = session.config.pluginmanager.get_plugin("terminalreporter")
        if reporter.stats.get("skipped"):
            reporter.write_line("Required tests were skipped. See the skip summary.", red=True)
            session.exitstatus = pytest.ExitCode.TESTS_FAILED
