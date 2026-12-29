"""List expected archive contents without extracting files."""
from pathlib import Path, PurePosixPath
import hashlib
import stat
import sys
import zipfile


def inventory(path):
    if path.stat().st_size>12000000 or path.suffix.lower()!='.zip':
        raise ValueError('check archive type or size')
    raw=path.read_bytes()
    if hashlib.md5(raw,usedforsecurity=False).hexdigest()!='60a307fd32ccb71d60beaf01a7f85502':
        raise ValueError('archive differs from published record')
    print(hashlib.sha256(raw).hexdigest())
    with zipfile.ZipFile(path) as book:
        if sum(i.file_size for i in book.infolist())>100000000:
            raise ValueError('expansion too large')
        seen=set()
        for i in book.infolist():
            name=PurePosixPath(i.filename.replace('\\','/'))
            if (name.is_absolute() or '..' in name.parts or ':' in str(name)
                    or stat.S_ISLNK(i.external_attr>>16) or str(name).casefold() in seen):
                raise ValueError('unsupported path')
            seen.add(str(name).casefold())
            category={'.dat':'candidate measurement','.xlsx':'simulation, exclude'}
            print(category.get(name.suffix.lower(),'inspect'),repr(i.filename))


if __name__=='__main__':
    inventory(Path(sys.argv[1]))
