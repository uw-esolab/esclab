"""Run with python -X utf8 -m esclab.models.sample_plotter_tiles.

Switch between Selected realization and Statistics in the lower-right tile.
Open Connections to inspect the network, then click a plot title to return.
"""

from esclab.models.sample_array_io import create_model as create_array_model


def create_model():
    model = create_array_model()
    model.add_plotter(model.source.signal, tab_title="Input", y1label="Input")
    model.add_plotter_simstats(tab_title="Statistics")
    model.add_network_graph()
    model.set_plotter_tiles([
        ["Input", "Spaghetti"],
        ["Percentile band", None],
    ], show_legends=False)

    # Try replacing the call above with any of these arrangements.
    # model.set_plotter_tiles()  # Near-square grid of all five plots
    # model.set_plotter_tiles(shape=(2, 1))  # Four choices below the first plot
    # model.set_plotter_tiles(["Input", None, "Statistics"], shape=(1, 3))
    return model


def main():
    model = create_model()
    while model.time < model.settings.stop_time:
        model.step()
    model.wait_for_plots()


if __name__ == "__main__":
    main()
