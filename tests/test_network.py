"""Unit tests for the PWSBooleanNetwork (Step 1)."""

import sys
import os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))

from src.network import PWSBooleanNetwork


def test_healthy_paternal_allele():
    """Test 1: Healthy paternal allele (AS_IC=0, no deletion)."""
    net = PWSBooleanNetwork(AS_IC=0, PWS_IC_deleted=0)
    state, steps = net.run_to_steady_state()

    assert state['PWS_IC_methylated'] == 0
    assert state['PWS_IC_active'] == 1
    assert state['SNRPN'] == 1
    assert state['MKRN3'] == 1
    assert state['MAGEL2'] == 1
    assert state['NDN'] == 1
    assert state['SNORD116'] == 1
    assert state['SNORD115'] == 1
    assert state['UBE3A_ATS'] == 1
    assert state['UBE3A'] == 0  # silenced by UBE3A-ATS
    print(f"  Paternal allele converged in {steps} steps")


def test_healthy_maternal_allele():
    """Test 2: Healthy maternal allele (AS_IC=1, no deletion)."""
    net = PWSBooleanNetwork(AS_IC=1, PWS_IC_deleted=0)
    state, steps = net.run_to_steady_state()

    assert state['PWS_IC_methylated'] == 1
    assert state['PWS_IC_active'] == 0
    assert state['SNRPN'] == 0
    assert state['MKRN3'] == 0
    assert state['MAGEL2'] == 0
    assert state['NDN'] == 0
    assert state['SNORD116'] == 0
    assert state['SNORD115'] == 0
    assert state['UBE3A_ATS'] == 0
    assert state['UBE3A'] == 1  # expressed because no UBE3A-ATS
    print(f"  Maternal allele converged in {steps} steps")


def test_pws_paternal_deletion():
    """Test 3: PWS paternal allele with deletion."""
    net = PWSBooleanNetwork(AS_IC=0, PWS_IC_deleted=1)
    state, steps = net.run_to_steady_state()

    assert state['PWS_IC_active'] == 0
    assert state['SNRPN'] == 0
    assert state['MKRN3'] == 0
    assert state['NDN'] == 0
    assert state['SNORD116'] == 0
    assert state['UBE3A'] == 1  # UBE3A-ATS is off, so UBE3A is on
    print(f"  PWS paternal deletion converged in {steps} steps")


if __name__ == '__main__':
    print("Test 1: Healthy paternal allele")
    test_healthy_paternal_allele()
    print("  PASSED")

    print("Test 2: Healthy maternal allele")
    test_healthy_maternal_allele()
    print("  PASSED")

    print("Test 3: PWS paternal deletion")
    test_pws_paternal_deletion()
    print("  PASSED")

    print("\nAll Step 1 tests passed!")
