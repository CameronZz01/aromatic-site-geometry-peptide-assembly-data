"""Run the per-arm encounter jobs, three at a time."""
from summarize import *
from time import sleep,monotonic
def staged():
    todo={z['arm'] for z in audit()}
    end=monotonic()+900
    with ProcessPoolExecutor(max_workers=3) as pool:
        jobs=[]
        while todo:
            check(monotonic()<end,sorted(todo))
            for f in jobs:
                if f.done():f.result()
            for arm in sorted(todo):
                if (D.parent/'water'/(arm+'.json')).exists():
                    todo.remove(arm)
                    jobs.append(pool.submit(run,arm))
            if todo:sleep(1)
        for f in jobs:f.result()
    collect()
if __name__=='__main__':staged()
