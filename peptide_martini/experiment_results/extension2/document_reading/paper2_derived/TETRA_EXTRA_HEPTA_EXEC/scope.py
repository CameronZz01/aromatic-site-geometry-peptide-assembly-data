"""Single portable sequence authority for the bounded 132-run low/E plan."""
COHORTS = {
    'tetra6': {'kind': 'tetrapeptide', 'family': 'G1', 'length': 4,
               'sequences': ('SKFF', 'SFKF', 'SFFK', 'KFFS', 'FKFS', 'FFKS'),
               'cores': ('KFF', 'FKF', 'FFK', 'KFF', 'FKF', 'FFK'),
               'embedding': ('N', 'N', 'N', 'C', 'C', 'C')},
    'hepta4': {'kind': 'heptapeptide', 'family': 'G4', 'length': 7,
               'sequences': ('SSKWWSS', 'SSWKWSS', 'SSWWKSS'),
               'cores': ('KWW', 'WKW', 'WWK'), 'embedding': ('NC2',) * 3},
    'hepta6': {'kind': 'heptapeptide', 'family': 'G6', 'length': 7,
               'sequences': ('SSWDFSS', 'SSWFDSS'),
               'cores': ('WDF', 'WFD'), 'embedding': ('NC2',) * 2},
}
AA3 = {'S': 'SER', 'K': 'LYS', 'F': 'PHE', 'W': 'TRP', 'D': 'ASP'}
