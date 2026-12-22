import gc


def test_tracer_module_import(tracer_cls):
    assert hasattr(tracer_cls, 'Tracer'), "Tracer class not found in mapflpy.tracer"


def test_class_instantiation(Tracer):
    t = Tracer()
    assert isinstance(t, Tracer)
    del t
    gc.collect()


def test_tracer_module_exports_only_tracer(tracer_cls):
    assert tracer_cls.__all__ == ["Tracer"]
    assert not hasattr(tracer_cls, "TracerMP")


def test_initial_state(tracer_instance, defaults):
    DEFAULT_PARAMS, DEFAULT_FIELDS = defaults
    merged = {**DEFAULT_PARAMS, **DEFAULT_FIELDS}
    assert tracer_instance.mapfl_id is not None
    assert tracer_instance._stale is True
    assert dict(tracer_instance._mapfl_params) == merged
