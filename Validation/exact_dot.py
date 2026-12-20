"""以二進位輸入的精確有理數逐位元核對 Swift。一般執行不需要 Python。"""
from collections import Counter
from fractions import Fraction
from pathlib import Path
from random import Random
import math
import struct
import subprocess
import tempfile

ROOT=Path(__file__).resolve().parents[1]
RNG=Random(20261221)


def bits(value):
    return format(int.from_bytes(struct.pack(">d",value),"big"),"x")


def draw():
    # 刻意增加次正規、大指數及中間尺度的比例。
    exponent=RNG.choice([0,1,2,1022,1023,1024,2045,2046,RNG.randrange(2047)])
    raw=(RNG.getrandbits(1)<<63) | (exponent<<52) | RNG.getrandbits(52)
    return struct.unpack(">d",raw.to_bytes(8,"big"))[0]


def cases():
    tiny=math.ulp(0.0)
    for _ in range(6000):
        n=RNG.choice([0,1,2,3,5,11,23,64])
        yield "random",[draw() for _ in range(n)],[draw() for _ in range(n)],abs(draw()) or 1.0
    for _ in range(3000):
        pairs=[(draw(),draw()) for _ in range(10)]
        pairs+=[(-a,b) for a,b in pairs]
        pairs.extend([(draw(),draw()),(tiny,tiny)])
        RNG.shuffle(pairs)
        x,y=zip(*pairs)
        yield "cancellation",list(x),list(y),abs(draw()) or 1.0
    for e in range(-1022,1024):
        base=math.ldexp(1.,e)
        # 正規格點的半個 ULP 以乘積表達，可低於最小次正規數。
        for neighbor in (base,math.nextafter(base,math.inf)):
            for sign in (-1,0,1):
                yield "tie",[neighbor,math.ulp(base),sign*tiny],[1.,.5,tiny],1.
    for e in range(0,52):
        for s in (-1,1):
            for count in (1,3,5):
                yield "subnormal",[s*tiny*count],[math.ldexp(1.,e)*tiny],math.ldexp(2.,e)*tiny
    for v in [float.fromhex("0x1.fffffffffffffp1023"),tiny,1.0]:
        yield "carry",[v]*8193,[v]*8193,v


def reference(x,y,d):
    n=sum((Fraction.from_float(a)*Fraction.from_float(b) for a,b in zip(x,y)),Fraction())
    try:
        return bits(float(n/Fraction.from_float(d)))
    except OverflowError:
        return "overflow"


def main():
    data=list(cases())
    lines=[" ".join(map(bits,[d]+x+y)) for _,x,y,d in data]
    with tempfile.TemporaryDirectory() as scratch:
        exe=Path(scratch)/"Dot"
        subprocess.run(["swiftc","-O","-parse-as-library","-swift-version","6",
                        *sorted((ROOT/"Sources/StatSwiftMatrixCore").glob("*.swift")),
                        ROOT/"Validation/DotReference.swift","-o",exe],check=True)
        result=subprocess.run([exe],input="\n".join(lines)+"\n",text=True,capture_output=True,check=True)
    observed=result.stdout.splitlines()
    if len(observed)!=len(data):
        raise AssertionError("輸出筆數不符")
    counts=Counter()
    for i,(kind,x,y,d) in enumerate(data):
        target=reference(x,y,d)
        if observed[i]!=target:
            raise AssertionError((i,kind,target,observed[i],lines[i]))
        counts[kind]+=1
    print(dict(counts))
    print("逐位元相同",sum(counts.values()),"其中捨入後溢位",observed.count("overflow"))


if __name__=="__main__":
    main()
