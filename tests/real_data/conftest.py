def pytest_configure(config):
    config.addinivalue_line("markers", "real_data: needs network access and a real SRA run + reference genome")
