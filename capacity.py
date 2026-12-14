"""Check capacity inequalities for the optional high-degree construction."""
for q in range(5,61):
    a=q-1
    assert [(u,v) for u in range(q) for v in range(q)
            if q*u==(q+1)*v]==[(0,0)]
    r=a//4
    f=a-r
    assert 2*r<=f<=a-r
    for core in range(0,q+1,2):
        # Worst case: expose every remaining core vertex. At most b
        # additional isolated dummy endpoints follow from b external edges.
        assert 2*a>=core and (2*a-core)//2<=3*q
        for b in range(r+1):
            for c in range(r-b+1):
                for pending in range(core+b+1):
                    left=4*f-b-pending
                    if left%2==0:
                        assert 0<=left//2<=3*q-b-c
        for side in range(0,core//2+1):
            assert a>=side and a-side<=3*q
            assert 2*f-r>=side+r and 2*f<=3*q-r
print('Capacity bounds checked for q=5..60')

