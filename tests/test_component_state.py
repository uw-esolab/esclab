"""Tracked component memory, discovery, and compatibility with existing ports."""

import numpy as np
import pytest

from esclab.simulate import Component, Model


class Accumulator(Component):
    initial = Component.Parameter(1.0)
    rate = Component.Input(2.0)
    result = Component.Output()
    energy = Component.State(0.0, units='J')

    def presim_setup(self):
        self.energy = self.initial
        self.steps = Component.State(0)

    def calculate(self):
        if self.model.is_converged:
            self.energy = self.result
            self.steps += 1
            return
        self.result = self.energy + self.rate * self.model.settings.timestep


def test_scalar_state_value_operations_and_metadata():
    state = Component.State(3.0, units='J')
    assert state.units == 'J'
    assert 2 * state - 1 == 5
    assert state / 2 == 1.5
    assert state ** 2 == 9
    assert -state == -3
    assert float(state) == 3.0
    assert state > 2
    np.testing.assert_allclose(np.sqrt(state), np.sqrt(3))
    state.set(value=5.0, units='kJ', name='stored')
    assert state.v == 5.0
    assert state.units == 'kJ'
    assert 'stored' in repr(state)


def test_nested_state_defaults_are_independent():
    shared = [1, 2]

    class Memory(Component):
        memory = Component.State({
            'values': np.array([3.0, 4.0]),
            'lists': [shared, shared],
        })

    first, second = Memory(), Memory()
    first.memory['values'][0] = -1
    first.memory['lists'][0].append(9)

    np.testing.assert_array_equal(second.memory['values'], [3, 4])
    np.testing.assert_array_equal(Memory.memory['values'], [3, 4])
    assert second.memory['lists'] == [[1, 2], [1, 2]]
    assert Memory.memory['lists'] == [[1, 2], [1, 2]]
    # Deep copying preserves aliases within a default's payload.
    assert first.memory['lists'][0] is first.memory['lists'][1]
    assert first.memory is not second.memory
    assert first.memory is not Memory.memory


def test_state_copy_keeps_existing_shallow_value_copy_semantics():
    state = Component.State({'values': [1, 2]})
    copied = state.copy()
    assert copied is not state.v
    assert copied['values'] is state.v['values']


def test_state_assignment_before_super_does_not_mutate_class_default():
    class Memory(Component):
        memory = Component.State(None, units='J')

        def __init__(self, value):
            self.memory = value
            super().__init__()

    first, second = Memory(2), Memory(3)
    assert first.memory.v == 2
    assert second.memory.v == 3
    assert Memory.memory.v is None
    assert first.memory.units == 'J'
    assert first.memory is not second.memory
    assert first.memory is not Memory.memory


@pytest.mark.parametrize('source_type', [
    Component.Input, Component.Output, Component.Parameter, Component.State,
])
@pytest.mark.parametrize('destination', ['memory', 'inlet', 'outlet', 'parameter'])
def test_wrapper_assignment_preserves_destination_and_unwraps_value(source_type, destination):
    class Values(Component):
        memory = Component.State(0)
        inlet = Component.Input()
        outlet = Component.Output()
        parameter = Component.Parameter()

    component = Values()
    source = source_type()
    source.v = np.array([2.0, 4.0])
    original = getattr(component, destination)

    setattr(component, destination, source)
    assert getattr(component, destination) is original
    assert original.v is source.v

    setattr(component, destination, None)
    assert getattr(component, destination) is original
    assert original.v is None


def test_inherited_states_respect_overrides_and_instance_declarations():
    class Parent(Component):
        inherited = Component.State([1])
        replaced = Component.State(2)
        hidden = Component.State(3)

    class Child(Parent):
        replaced = Component.State(4)
        hidden = None

        def __init__(self):
            self.before_super = Component.State(5)
            super().__init__()
            self.after_super = Component.State(6)

    child = Child()
    child.name = 'child'
    states = child.get_states()
    assert isinstance(states, tuple)
    assert all(state.name == '' for state in states)
    child.auto_assign_names()
    assert {state.name for state in states} == {
        'child.inherited', 'child.replaced', 'child.before_super', 'child.after_super',
    }
    assert child.replaced.v == 4
    assert child.hidden is None
    child.inherited[0] = 9
    assert Parent().inherited[0] == 1
    assert Child().inherited[0] == 1
    assert child.get_inputs() == ()
    assert child.get_outputs() == ()


def test_state_discovery_finds_later_declarations_without_changing_names():
    component = Component()
    assert component.get_states() == ()
    component.memory = Component.State(1)
    states = component.get_states()
    assert len(states) == 1
    assert states[0] is component.memory
    assert component.memory.name == ''

    component.memory.set(name='custom')
    component.name = 'component'
    component.additional = Component.State(2)
    states = component.get_states()
    assert {id(state) for state in states} == {
        id(component.memory), id(component.additional),
    }
    assert component.memory.name == 'custom'
    assert component.additional.name == ''

    assert component.auto_assign_names() == []
    component.name = 'renamed'
    assert {state.name for state in component.get_states()} == {
        'component.memory', 'component.additional',
    }
    component.auto_assign_names()
    assert {state.name for state in component.get_states()} == {
        'renamed.memory', 'renamed.additional',
    }


def test_simulation_discovers_setup_states_without_recording_them():
    model = Model()
    model.accumulator = Accumulator()
    model.accumulator.name = 'storage'
    assert [state.name for state in model.accumulator.get_states()] == ['']

    model.initialize()
    assert {state.name for state in model.accumulator.get_states()} == {
        'storage.energy', 'storage.steps',
    }
    assert model.accumulator.energy.v == 1.0
    assert model.accumulator.energy.units == 'J'
    for _ in range(3):
        model.step()

    assert model.accumulator.energy.v == 7.0
    assert model.accumulator.steps.v == 3
    assert model.historian == {
        'time': [0, 1, 2],
        'timestep': [1, 1, 1],
        'iterations': [1, 1, 1],
        'storage.result': [3, 5, 7],
    }
    assert len(model.accumulator.get_inputs()) == 1
    assert len(model.accumulator.get_outputs()) == 1


@pytest.mark.parametrize('state_as_source', [True, False])
def test_state_cannot_be_connected(state_as_source):
    model = Model()
    model.accumulator = Accumulator()
    component = model.accumulator
    if state_as_source:
        source, destination, expected_type = component.energy, component.rate, 'Component.Output'
    else:
        source, destination, expected_type = component.result, component.energy, 'Component.Input'

    with pytest.raises(RuntimeError, match=expected_type):
        model.connect(source, destination)

    assert not component.energy.is_connected
    assert not component.result.is_connected
    assert not component.rate.is_connected
    assert component.rate.connection is None
    assert not hasattr(component.energy, 'connection')
