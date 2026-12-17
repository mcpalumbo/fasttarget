"""Node metrics on the metabolic network, and the null model they are compared to.

extended_network_metrics writes MGT_random_networks.tsv and
MGT_network_comparison.tsv, which are where the z-scores against the null come
from, and add_network_gene_metrics turns the per-reaction values into the
per-gene columns of MGT_betweenness_centrality.tsv.

The null has to be the same graph re-wired: same nodes, same edges, same number
of self-loops. If it drifts, every comparison is against a network of a different
density and nothing in the output says so.
"""

import json

import networkx as nx
import pandas as pd
import pytest

from ftscripts.pathways import add_network_gene_metrics, extended_network_metrics


# A small directed network with one self-loop and a node nothing points at.
EDGES = [('R1', 'R2'), ('R2', 'R3'), ('R3', 'R1'), ('R3', 'R4'),
         ('R4', 'R5'), ('R5', 'R4'), ('R6', 'R1'), ('R2', 'R2')]
FAST = {'random_networks': 20, 'seed': 42, 'pagerank_alpha': 0.85}


@pytest.fixture
def graph():
    network = nx.DiGraph()
    network.add_edges_from(EDGES)
    return network


def _run(graph, destination, settings=FAST, prefix='MGT'):
    metrics = extended_network_metrics(graph, str(destination), prefix, dict(settings))
    return metrics, {
        'nulls': pd.read_csv(destination / f'{prefix}_random_networks.tsv', sep='\t'),
        'comparison': pd.read_csv(destination / f'{prefix}_network_comparison.tsv', sep='\t'),
        'reactions': pd.read_csv(destination / f'{prefix}_reaction_metrics.tsv', sep='\t'),
        'parameters': json.loads((destination / f'{prefix}_network_parameters.json').read_text()),
    }


# --- the observed network ---------------------------------------------------

def test_every_reaction_gets_a_value_for_every_metric(graph, tmp_path):
    metrics, written = _run(graph, tmp_path)
    assert set(metrics) == {'pagerank', 'in_degree', 'out_degree'}
    for values in metrics.values():
        assert set(values) == set(graph.nodes())
    assert set(written['reactions']['reaction']) == set(graph.nodes())


def test_pagerank_is_a_distribution_over_the_reactions(graph, tmp_path):
    metrics, _ = _run(graph, tmp_path)
    assert sum(metrics['pagerank'].values()) == pytest.approx(1.0)


def test_the_degrees_are_the_networks_own(graph, tmp_path):
    metrics, _ = _run(graph, tmp_path)
    assert metrics['in_degree']['R1'] == 2, 'from R3 and R6'
    assert metrics['out_degree']['R6'] == 1
    assert metrics['in_degree']['R6'] == 0
    assert metrics['in_degree']['R2'] == 2, 'the self-loop counts once in and once out'
    assert metrics['out_degree']['R2'] == 2


def test_the_network_that_was_measured_is_recorded(graph, tmp_path):
    _, written = _run(graph, tmp_path)
    assert written['parameters']['nodes'] == 6
    assert written['parameters']['edges'] == len(EDGES)
    assert written['parameters']['self_loops'] == 1
    assert written['parameters']['random_networks'] == 20
    assert written['parameters']['seed'] == 42


# --- the null model ---------------------------------------------------------

def test_one_row_per_random_network(graph, tmp_path):
    _, written = _run(graph, tmp_path)
    assert len(written['nulls']) == 20
    assert list(written['nulls']['iteration']) == list(range(20))


def test_every_null_keeps_the_size_and_the_self_loops_of_the_observed_network(graph, tmp_path, monkeypatch):
    """The comparison only means anything if the nulls differ from the network in
    their wiring and in nothing else."""
    import ftscripts.pathways as pathways
    seen = []
    original = nx.number_weakly_connected_components

    def record(network):
        seen.append((network.number_of_nodes(), network.number_of_edges(),
                     nx.number_of_selfloops(network)))
        return original(network)

    monkeypatch.setattr(pathways.nx, 'number_weakly_connected_components', record)
    _run(graph, tmp_path)
    observed, nulls = seen[0], seen[1:]
    assert observed == (6, len(EDGES), 1)
    assert len(nulls) == 20
    assert set(nulls) == {observed}


def test_the_same_seed_gives_the_same_nulls(graph, tmp_path):
    """The thesis compares against MGT_random_networks.tsv, so re-running the
    pipeline has to reproduce it."""
    _, first = _run(graph, tmp_path / 'a')
    _, second = _run(graph, tmp_path / 'b')
    pd.testing.assert_frame_equal(first['nulls'], second['nulls'])


def test_a_different_seed_gives_different_nulls(graph, tmp_path):
    _, first = _run(graph, tmp_path / 'a')
    _, second = _run(graph, tmp_path / 'b', settings=dict(FAST, seed=7))
    assert not first['nulls'].equals(second['nulls'])


# --- the comparison ---------------------------------------------------------

def test_every_global_metric_is_compared(graph, tmp_path):
    _, written = _run(graph, tmp_path)
    assert set(written['comparison']['metric']) == {
        'pagerank_max', 'pagerank_std', 'in_degree_std', 'out_degree_std',
        'weak_components', 'strong_components'}


def test_the_comparison_is_the_observed_value_against_the_nulls(graph, tmp_path):
    _, written = _run(graph, tmp_path)
    nulls, comparison = written['nulls'], written['comparison'].set_index('metric')
    for metric, row in comparison.iterrows():
        assert row['null_mean'] == pytest.approx(nulls[metric].mean())
        assert row['null_min'] == pytest.approx(nulls[metric].min())
        assert row['null_max'] == pytest.approx(nulls[metric].max())
        assert row['difference'] == pytest.approx(row['observed'] - row['null_mean'])


def test_a_z_score_is_computed_where_the_nulls_vary(graph, tmp_path):
    _, written = _run(graph, tmp_path)
    assert (written['comparison']['null_std'] > 0).all()
    assert written['comparison']['z_score'].notna().all()


def test_a_null_with_no_spread_gives_no_z_score(tmp_path):
    """Dividing by a zero spread would be an infinity, which reads as an extremely
    significant result rather than as a constant.

    Three nodes and all six directed edges between them: there is only one graph
    with that many edges, so every null is the same and nothing varies.
    """
    complete = nx.DiGraph()
    complete.add_edges_from((a, b) for a in 'XYZ' for b in 'XYZ' if a != b)
    _, written = _run(complete, tmp_path)
    comparison = written['comparison'].set_index('metric')

    # Every null is the observed graph, so nothing differs from the mean.
    assert comparison['difference'].abs().max() < 1e-12
    # The counted metrics are exactly constant and get no z-score. pagerank_max is
    # not: its solver leaves a spread around 1e-17, enough for the code to divide.
    constant = ['weak_components', 'strong_components', 'in_degree_std', 'out_degree_std']
    assert (comparison.loc[constant, 'null_std'] == 0).all()
    assert comparison.loc[constant, 'z_score'].isna().all()


def test_the_recorded_graph_fingerprint_follows_the_edges_and_not_the_seed(graph, tmp_path):
    _, first = _run(graph, tmp_path / 'a')
    _, reseeded = _run(graph, tmp_path / 'b', settings=dict(FAST, seed=7))
    assert first['parameters']['edges_sha256'] == reseeded['parameters']['edges_sha256']

    changed = graph.copy()
    changed.add_edge('R6', 'R5')
    _, other = _run(changed, tmp_path / 'c')
    assert other['parameters']['edges_sha256'] != first['parameters']['edges_sha256']


# --- the settings -----------------------------------------------------------

@pytest.mark.parametrize('value', [0, -1, 2.5, True, 'many', None])
def test_a_bad_number_of_random_networks_is_refused(graph, tmp_path, value):
    with pytest.raises(ValueError, match='random_networks must be a positive integer'):
        extended_network_metrics(graph, str(tmp_path), 'MGT', dict(FAST, random_networks=value))


@pytest.mark.parametrize('settings', [{'seed': 1.5}, {'seed': True}, {'seed': 'x'},
                                      {'pagerank_alpha': 0}, {'pagerank_alpha': 1},
                                      {'pagerank_alpha': 1.5}])
def test_a_bad_seed_or_damping_factor_is_refused(graph, tmp_path, settings):
    with pytest.raises(ValueError, match='seed must be an integer'):
        extended_network_metrics(graph, str(tmp_path), 'MGT', dict(FAST, **settings))


def test_the_defaults_are_the_ones_the_template_config_carries(graph, tmp_path):
    extended_network_metrics(graph, str(tmp_path), 'MGT', None)
    parameters = json.loads((tmp_path / 'MGT_network_parameters.json').read_text())
    assert (parameters['random_networks'], parameters['seed'],
            parameters['pagerank_alpha']) == (100, 42, 0.85)


# --- from reactions to genes ------------------------------------------------

def test_a_gene_takes_the_highest_value_of_its_reactions(graph, tmp_path):
    table = pd.DataFrame({'gene': ['g1', 'g2']})
    mapping = {'g1': ['R1', 'R4'], 'g2': ['R6']}
    result = add_network_gene_metrics(table, graph, mapping, str(tmp_path), 'MGT', dict(FAST))
    metrics = pd.read_csv(tmp_path / 'MGT_reaction_metrics.tsv', sep='\t').set_index('reaction')
    assert result.loc[0, 'MGT_pagerank'] == pytest.approx(
        max(metrics.loc['R1', 'pagerank'], metrics.loc['R4', 'pagerank']))
    assert result.loc[1, 'MGT_in_degree'] == 0, 'R6 has nothing pointing at it'


def test_a_gene_outside_the_network_is_left_blank_not_zero(graph, tmp_path):
    """Zero would say the reaction is peripheral. Blank says it is not in the model,
    which is a different claim and the one the data supports."""
    table = pd.DataFrame({'gene': ['g1', 'absent']})
    mapping = {'g1': ['R1'], 'absent': ['R99']}
    result = add_network_gene_metrics(table, graph, mapping, str(tmp_path), 'MGT', dict(FAST))
    assert pd.isna(result.loc[1, 'MGT_pagerank'])
    assert result.loc[0, 'MGT_pagerank'] > 0


def test_a_gene_the_mapping_does_not_mention_is_left_blank(graph, tmp_path):
    table = pd.DataFrame({'gene': ['g1', 'unmapped']})
    result = add_network_gene_metrics(table, graph, {'g1': ['R1']}, str(tmp_path), 'MGT', dict(FAST))
    assert pd.isna(result.loc[1, 'MGT_pagerank'])


def test_the_gene_columns_are_named_after_the_analysis(graph, tmp_path):
    table = pd.DataFrame({'gene': ['g1']})
    result = add_network_gene_metrics(table, graph, {'g1': ['R1']}, str(tmp_path), 'PTOOLS', dict(FAST))
    assert [column for column in result.columns if column != 'gene'] == [
        'PTOOLS_pagerank', 'PTOOLS_in_degree', 'PTOOLS_out_degree']
