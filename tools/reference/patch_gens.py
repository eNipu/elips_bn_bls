import re

gens = open('/tmp/kss16_gens.txt').read()

def parse_block(text, name):
    m = re.search(r'static const limb_t %s(?:\[16\])?\[.*?\] = \{(.*?)\};' % name, text, re.S)
    body = m.group(1)
    if name in ('EP2_GEN_X', 'EP2_GEN_Y'):
        rows = re.findall(r'\{([^{}]*)\}', body)
        out = []
        for r in rows:
            vals = re.findall(r'UINT64_C\((0x[0-9a-fA-F]+)\)', r)
            assert len(vals) == 6, (name, len(vals))
            out.append(vals)
        return out
    vals = re.findall(r'UINT64_C\((0x[0-9a-fA-F]+)\)', body)
    assert len(vals) == 6
    return vals

gx = parse_block(gens, 'EP_GEN_X')
gy = parse_block(gens, 'EP_GEN_Y')
g2x = parse_block(gens, 'EP2_GEN_X')
g2y = parse_block(gens, 'EP2_GEN_Y')

def fmt6(vals, indent='        '):
    return ',\n'.join(indent + 'UINT64_C(%s)' % v for v in vals)

def fmt16(rows, indent='    '):
    lines = []
    for i, r in enumerate(rows):
        comma = ',' if i < len(rows) - 1 else ''
        lines.append(indent + '{' + ', '.join('UINT64_C(%s)' % v for v in r) + '}' + comma)
    return '\n'.join(lines)

path = 'include/elips/kss16_params.h'
src = open(path).read()

def replace_block(src, name, new_body):
    pat = re.compile(r'(static const limb_t %s(?:\[16\])?\[\d*\] = \{).*?(\};)' % name, re.S)
    m = pat.search(src)
    assert m, name
    return src[:m.start()] + m.group(1) + '\n' + new_body + '\n    ' + m.group(2) + src[m.end():]

src = replace_block(src, 'EP_GEN_X', fmt6(gx))
src = replace_block(src, 'EP_GEN_Y', fmt6(gy))
src = replace_block(src, 'EP2_GEN_X', fmt16(g2x))
src = replace_block(src, 'EP2_GEN_Y', fmt16(g2y))
open(path, 'w').write(src)
print('patched', path)
