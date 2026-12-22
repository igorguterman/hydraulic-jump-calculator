from math import isclose
from .core import SlurryInput, calculate_case, goncharov_w

def test_goncharov_reference_point():
    assert isclose(goncharov_w(0.04, 15)[0], 0.001263)

def test_three_threads_keep_per_thread_flow():
    result = calculate_case(SlurryInput(960.81208, 3, 0.49, 2590.0))
    assert abs(result.flow_per_thread_m3_h - 320.2706933) < 1e-6

def test_all_methods_are_visible():
    result = calculate_case(SlurryInput(240.2897833, 1, 0.49, 2590.0))
    assert len(result.methods) == 3
    assert result.methods[0].critical_velocity_m_s != result.methods[1].critical_velocity_m_s
    assert result.methods[1].critical_velocity_m_s == result.methods[2].critical_velocity_m_s
