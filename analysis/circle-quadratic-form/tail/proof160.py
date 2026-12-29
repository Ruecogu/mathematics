"""Main entry point. Run python -B proof160.py [workers [sections...]]."""
import sys
import verify
# Start the expensive sections at a useful mesh. Same intervals and row proof.
verify.SECTIONS[2]=(-3,0,736,736)
verify.SECTIONS[3]=(0,2,928,928)
if __name__=="__main__":
    args=list(map(int,sys.argv[1:]))
    verify.main(160,args[0] if args else 6,args[1:] or [0,1,2,3])
