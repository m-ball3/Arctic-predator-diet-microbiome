cat > scp_fastq.sh << 'EOF'
#!/bin/bash
HOST="mball3@klone.hyak.uw.edu"
SRC="/gscratch/coenv/mball3/530-meta-analysis/fastq"
DEST="/z/MB-meta_analysis/SRA_fastq"
mkdir -p "$DEST"

ssh "$HOST" "cd $SRC && find . -type f" > filelist.txt

while read -r f; do
  [ -f "$DEST/$f" ] && continue
  mkdir -p "$DEST/$(dirname "$f")"
  until scp "$HOST:$SRC/$f" "$DEST/$f.part"; do
    echo "Retrying $f in 30s"; sleep 30
  done
  mv "$DEST/$f.part" "$DEST/$f"
done < filelist.txt
echo "All files copied"
EOF
chmod +x scp_fastq.sh
./scp_fastq.sh