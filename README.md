# JoinQuartet

A research prototype to screen short metagenomic reads for four local DNA junctions consistent with excision and circularization. Independent implementation based on the [public description of Claude Conjectures #19](https://conjectures.claude.com/genome-gazing/19). No original code, training labels or site coordinates were used.

[検証結果](検証結果.md) · [再実行の手順](検証手順.md)

## 目的

同じ試料に挿入型と欠失型が混在するとき、切り出されたDNAの両端も連結していれば、左右2種類ずつの配列から4通りの接合が生じ得ます。これを参照ゲノムなしで探索します。

```text
                 右の配列
                 R0       R1
左の配列    L0   00       01
            L1   10       11
```

例えば 00 が復元型なら 11 が環状化候補、01 と 10 が挿入型の境界です。番号は配列順に決めているので、00 が常に復元型とは限りません。4通りが観測されても、別々の菌株、逆位、反復、タンデム重複、ライブラリ由来のキメラなどの説明が残ります。環状分子、細胞分化、種帰属、タンパク質の産生を確定するツールではありません。

## インストールとテスト

Linux、C++17、OpenMP、zlib開発ヘッダー、GNU make、Python 3.9 以上で使えます。ドメイン検索だけは Biopython と HMMER3 が追加で必要です。参照照合には別途 DIAMOND を使えます。

```bash
make
make test
```

テストは作業用の一時領域に人工FASTQを生成します。外部データは不要です。

## 実行

```bash
python3 run.py --bits 33 --threads 16 --out sample_run --sample A_R1.fq.gz,A_R2.fq.gz --sample B_R1.fq.gz,B_R2.fq.gz
python3 summary.py sample_run/results.tsv
```

- 1試料なら2つ目の `--sample` を省きます。最初の試料だけでグラフを作り、各試料で同じ接合部を再集計します。重複するデータを複数回与えないでください。
- 入力は通常の4行形式FASTQまたはgzip版で、1行8190文字以内、最終改行あり。単端はファイル名、ペアは `R1,R2`、交互配置ペアは `i:reads.fq.gz` とします。各ペアのIDは空白以前が一致する必要があります（末尾 /1、/2 は除外）。同じ試料の分割ファイルは同一の `--sample` に空白区切りで列挙します。ファイル名にカンマを使わないでください。
- メモリの目安はハッシュ表だけで 8 × 2^bits バイト。25 は256 MiB、30 は8 GiB、33 は64 GiB。加えて候補と集計用メモリが必要です。RAMに余裕を持たせ、占有率エラー時は大きい表で新しい出力先へ再実行してください。分割ファイル単位で並列化するので、1組だけのFASTQでは読み取りが1スレッドです。
- 出力先は未作成のパスを指定します。`run.log` に実行コマンドと診断が残ります。入力パスを含むので公開時に注意してください。
- ドメインを調べる場合は `--hmm profiles.hmm` を追加します。複数のアミノ酸用プロファイルを連結したHMMER形式も使えます。`python3 summary.py sample_run/results.tsv sample_run/domains.tsv` で集計します。

## 判定と出力

1. `jq4 discover` は両鎖を統合した23-merの de Bruijn グラフを作成します。各方向で2回以上観測された延長塩基を残し、2分岐から分岐のない区間を追跡します。両側に分岐を持つ3経路から4番目の組み合わせを予測し、方向と並びを正規化します。共通配列長は0〜16塩基、各側の延長は最大600塩基です。この探索条件は独自仕様です。
2. `graph.tsv` に左右各2本の配列と共通長を出します。左右をそのまま連結すると共通部分が重複します。`quartet.py` の records 関数で重複分を除き、共通部分の中央付近に検査位置を設定します。
3. `jq4 count` は左右各15塩基の完全一致を両鎖で調べます。Nを含む窓は除外し、同じペアの両端や同一リード内の反復は各プローブにつき1断片と数えます。異なるリードID間でPCR重複を除去する処理はありません。
4. `results.tsv` の n00〜n11 は合算支持数、sample列は各試料の同順の値です。minimum は4つの最小値、pass2 と pass5 はそれぞれ全4接合部が2、5断片以上のときに1です。unique は4プローブが候補集合内で各1回のみ現れる場合に1です。ゲノム全体での一意性は保証しません。
5. 比較用に各候補の左側と次の候補の右側を組み合わせ、既存プローブと一致する対照は除きます。control_valid は残った組み合わせ数、control_hits2 はそのうち合計2断片以上の数です。これは偶発的な配列一致の点検用で、生物学的な偽陽性率の推定には使えません。
6. `summary.py` は試料別、全試料それぞれで成立（every_sample）、合算（pooled）を区別します。unshared は unique=1 の数です。profile_hits は該当候補のうち1か所以上でプロファイルが境界をまたぐ候補数です。プロファイル検索を省略した場合の0は未評価です。
7. オプションの `proteins.fa` は合算2断片以上の各候補について4接合部を6フレームで翻訳し、境界を含む停止コドン間の断片を抽出します。標準遺伝暗号を仮定します。`domains.tsv` は HMMER の独立E値 ≤ 0.001、アラインメントが境界の両側に各10残基以上のヒットです。完全長タンパク質や触媒機能を判定していません。候補集合のサイズによりE値は変化します。
8. 任意の参照タンパク質DBに対する DIAMOND blastp の標準12列出力は `python3 reference.py matches.tsv > reference.tsv` で集計できます。アラインメント長50以上、同一率60%以上、E値 ≤ 1e-5、両側各10残基以上を要求します。保存ドメインだけの一致でも通るため分類同定には使えません。

## 適用範囲

候補IDはそのグラフ内でのみ有効です。分類群を絞らず候補を探索するため、メタゲノム全体の数と原報の特定系統の数は直接比較できません。長い反復、複雑な分岐、低頻度の欠失、環状DNAの消失、片方の状態しかない試料では検出を逃します。シアノバクテリアでは、切り出しに加えて逆位も伴う複雑な再構成や、ヘテロシスト由来DNAが少ない試料に特に注意が必要です。独立試料と陰性対照を分けて評価し、系統の帰属はMAGなどの長い周辺配列で別に検証してください。

## 出典

- [Claude Conjectures #19](https://conjectures.claude.com/genome-gazing/19)
- [PRJNA594786](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA594786)
- [Calothrix sp. NIES-4101 のゲノム再構成](https://pubmed.ncbi.nlm.nih.gov/38305573/)
