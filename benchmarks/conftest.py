"""Preserve pytest's exact case identifiers in historical JUnit reports."""


def pytest_collection_modifyitems(items):
    for item in items:
        item.user_properties.append(("benchmark_nodeid", item.nodeid))
