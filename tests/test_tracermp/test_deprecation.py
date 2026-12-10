"""Tests for the deprecation of ``TracerMP``."""
import pytest


def test_tracermp_emits_deprecation_warning(TracerMP):
    with pytest.warns(DeprecationWarning, match="TracerMP is deprecated") as record:
        TracerMP()
    assert record[0].filename == __file__


def test_tracermp_survives_a_validation_error(TracerMP, default_fields_aspaths, launch_points):
    br, bt, bp = default_fields_aspaths
    with pytest.warns(DeprecationWarning):
        tracer = TracerMP(br, bt, bp)
    with tracer:
        tracer["dsmult_"] = 0.0
        with pytest.raises(ValueError, match="dsmult_"):
            tracer.run()
        tracer["dsmult_"] = 1.0
        tracer.run()
        traces = tracer.trace(launch_points[:, :4], buffer_size=100)
        assert traces.geometry.shape[2] == 4
