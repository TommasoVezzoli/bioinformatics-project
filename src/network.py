"""Boolean network model for the PWS/AS imprinted locus (chromosome 15q11-q13)."""


# All node names in the network
NODE_NAMES = [
    'AS_IC', 'PWS_IC_deleted', 'PWS_IC_methylated', 'PWS_IC_active',
    'SNRPN', 'MKRN3', 'MAGEL2', 'NDN', 'SNHG14',
    'SNORD116', 'SNORD115', 'UBE3A_ATS', 'UBE3A',
]

# External parameters that do not change during simulation
EXTERNAL_PARAMS = {'AS_IC', 'PWS_IC_deleted'}


class PWSBooleanNetwork:
    """Boolean network for one allele of the PWS/AS imprinted locus."""

    def __init__(self, AS_IC: int = 0, PWS_IC_deleted: int = 0):
        """
        Initialize network for one allele.

        Args:
            AS_IC: 1 if this is the maternal allele (AS-IC active), 0 if paternal.
            PWS_IC_deleted: 1 if the PWS-IC region is deleted on this allele.
        """
        self.state: dict[str, int] = {name: 0 for name in NODE_NAMES}
        self.state['AS_IC'] = AS_IC
        self.state['PWS_IC_deleted'] = PWS_IC_deleted

    def get_state(self) -> dict[str, int]:
        """Return current state of all nodes as {name: 0_or_1}."""
        return dict(self.state)

    def set_state(self, state: dict[str, int]) -> None:
        """Override current state with provided values."""
        for key, val in state.items():
            if key in self.state:
                self.state[key] = val

    def update(self) -> dict[str, int]:
        """Apply all Boolean rules synchronously. Return new state."""
        s = self.state  # previous state
        new = {}

        # External parameters stay fixed
        new['AS_IC'] = s['AS_IC']
        new['PWS_IC_deleted'] = s['PWS_IC_deleted']

        # Boolean update rules
        new['PWS_IC_methylated'] = s['AS_IC']
        new['PWS_IC_active'] = int((not s['PWS_IC_methylated']) and (not s['PWS_IC_deleted']))
        new['SNRPN'] = s['PWS_IC_active']
        new['MKRN3'] = s['PWS_IC_active']
        new['MAGEL2'] = s['PWS_IC_active']
        new['NDN'] = s['PWS_IC_active']
        new['SNHG14'] = s['PWS_IC_active']
        new['SNORD116'] = s['SNHG14']
        new['SNORD115'] = s['SNHG14']
        new['UBE3A_ATS'] = s['SNHG14']
        new['UBE3A'] = int(not s['UBE3A_ATS'])

        self.state = new
        return dict(self.state)

    def run_to_steady_state(self, max_steps: int = 20) -> tuple[dict[str, int], int]:
        """
        Run update() repeatedly until state stops changing.

        Returns:
            (final_state, num_steps_to_converge)
        """
        for step in range(1, max_steps + 1):
            old = dict(self.state)
            self.update()
            if self.state == old:
                return dict(self.state), step
        return dict(self.state), max_steps

    def run_to_steady_state_with_pins(
        self,
        pinned_nodes: dict[str, int],
        max_steps: int = 20,
    ) -> tuple[dict[str, int], int]:
        """
        Run to steady state, but after each update, force pinned nodes
        back to their specified values.

        Args:
            pinned_nodes: {node_name: forced_value} for nodes under perturbation.

        Returns:
            (final_state, num_steps_to_converge)
        """
        for step in range(1, max_steps + 1):
            old = dict(self.state)
            self.update()
            for node, val in pinned_nodes.items():
                self.state[node] = val
            if self.state == old:
                return dict(self.state), step
        return dict(self.state), max_steps
