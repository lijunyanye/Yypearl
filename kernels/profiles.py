from collections import defaultdict
def by_genus(weights):
    groups=defaultdict(dict)
    for p,m in weights.items():
        if len(p)==7 and m>0:
            groups[p[:-1]][p]=m
    return groups
