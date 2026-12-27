"""Command logging uses the module logger without hijacking child stdout files."""

import sys

import pytest

from mhctools import process_helpers


@pytest.mark.parametrize("logging_fails", [False, True])
def test_command_log_does_not_attach_file_handler_to_child_stdout(
        tmp_path, monkeypatch, logging_fails):
    handlers = []
    original = process_helpers.logging.FileHandler

    def track(*args, **kwargs):
        handler = original(*args, **kwargs)
        handlers.append(handler)
        return handler

    logged = []
    monkeypatch.setattr(process_helpers.logging, "FileHandler", track)
    if logging_fails:
        def fail(*args):
            raise ValueError("logging failed")
        monkeypatch.setattr(process_helpers.logger, "debug", fail)
        # Keep this test about logging error propagation without starting children.
        monkeypatch.setattr(process_helpers.AsyncProcess, "start", lambda self: None)
    else:
        monkeypatch.setattr(
            process_helpers.logger, "debug", lambda msg, *args: logged.append(msg % args))

    with (tmp_path / "output.txt").open("w+") as output:
        commands = {output: [sys.executable, "-c", "print('prediction output')"]}
        if logging_fails:
            with pytest.raises(ValueError, match="logging failed"):
                process_helpers.run_multiple_commands_redirect_stdout(commands, process_limit=1)
        else:
            process_helpers.run_multiple_commands_redirect_stdout(commands, process_limit=1)
            output.seek(0)
            assert output.read().strip() == "prediction output"
            assert any("Running command:" in message for message in logged)
        assert not output.closed  # the caller still owns the command stream
    assert handlers == []
