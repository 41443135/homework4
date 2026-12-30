# 41443135

作業四

## 解題說明
想法<br>
Triple結構:用來打包稀疏矩陣裡的一個非零項包含 row（列）col（欄）與 value（數值）方便在建表,複製與運算時傳遞座標資料<br>
MatrixNode結構:代表稀疏矩陣串列中的一個節點存有 row、col、value、isHeader 以及 rowLink（列走訪／環狀指標）、colLink（欄環狀指標)和 availNext（回收池專用指標 避免跟矩陣連線搞混）<br>
Matrix類別:參考課本Program 4.29的程式,但改成整張矩陣共用一個 headnode,headnode->rowLink 指向維度節點（存 rows、cols 與非零項數量 nnz）,非零元素節點則按列、欄順序串成主走訪鏈並接上對應的欄環狀串列<br>
BorrowNode 與 ReturnNode:回收池 avail 有節點就先拿來重複用 沒有才new 不用或拆掉的節點先放回avail,最後在程式結束前等 A、B 離開 {} 作用域解構完,再呼叫 ReleaseAvail(),真正delete掉避免記憶體洩漏<br>
複製建構子、賦值運算子與解構子:複製與賦值都做深拷貝 各自拿獨立節點,不會共用同一批指標,賦值運算子會先判斷this == &a 避免自己指定給自己時把資料清掉,解構子則把整張矩陣的節點（含維度節點與 headnode)還給avail<br>
operator>> 與 operator<<:讀入時先讀維度 再逐行讀 (row, col, value) 三元組直到-1-1 0 結束,略過0與越界項後重建內部結構,輸出時則依照老師要求的格式,把整張二維矩陣補0印出來 一列換一行<br>
operator+ 與 operator-（Combine）:先檢查兩矩陣維度是否一致,再把兩邊的非零項照 (row, col) 同步合併,同座標就相加或相減,算出來變0就不保留，最後重建結果矩陣<br>
Transpose():把原矩陣每個非零項的 (row, col, value) 翻轉成 (col, row, value),重新排好順序後建立轉置後的矩陣<br>
operator*：先確認 A.Cols() == B.Rows(),把符合 A.col == B.row 的項次相乘得到 (A.row, B.col, value),再依 (row, col) 排序、合併同座標乘積並濾掉 0,最後建出結果矩陣<br>
##舉例說明
A矩陣:<br>
[0 4 0<br>
0 7 3<br>
0 4 0]<br>
B矩陣:<br>
[1 3 0<br>
0 0 3<br>
0 4 0]<br>

|A 的項 |配對到的 B 項與乘積 (r, c, v)|累積後的結果矩陣|
|---|---|---|
|(0, 1) = 4| (1, 2) = 3 -> (0, 2, 12)|[0 0 12 0 0 0 0 0 0]|
|(1, 1) = 7|(1, 2) = 3 -> (1, 2, 21)|[0 0 12 0 0 21 0 0 0]|
|(1, 2) = 3|(2, 1) = 4 -> (1, 1, 12)|[0 0 12 0 12 21 0 0 0]|
|(2, 1) = 4|(1, 2) = 3 -> (2, 2, 12)|[0 0 12 0 0 21 0 0 12]|

串列示意:
```
headnode -> dimNode(3, 3, 4) -> [0,1,4] -> [1,1,7] -> [1,2,3] -> [2,1,4] -> headnode
```
空矩陣（或維度為 0）：
```
headnode -> dimNode(0, 0, 0) -> headnode
```

## 輸入格式
先給維度 rows cols,接著每行一個三元組 r c v,最後用 -1 -1 0 結束,例如：<br>
3 3<br>
0 1 4<br>
1 1 7<br>
1 2 3<br>
2 1 4<br>
-1 -1 0<br>
## 選單功能<br>
1.(A + B)<br>
2.(A - B)<br>
3.(A * B)<br>
4.Transpose<br>
5.Show A and B<br>
0.Exit<br>
## 程式實作
```cpp
#include <fstream>//讀寫檔案用（用來載入 A.txt B.txt）
#include <iostream>
#include <sstream>//字串串流（把每一行文字拆成數字）
#include <string>
using namespace std;
struct Triple {//三元組：記錄矩陣裡「一個非零元素」的位置與數值
    //橫列直行
    int row;//列（水平）
    int col;//行（垂直）
    int value;
    Triple(int r = 0, int c = 0, int v = 0) : row(r), col(c), value(v) {}//建構子 預設都填0
};
struct MatrixNode {//矩陣串列節點（同時支援回收池）
    int row;
    int col;
    int value;
    bool isHeader;//標記這是不是共用標頭節點
    MatrixNode* rowLink;//往同一列/主走訪鏈的下一個節點
    MatrixNode* colLink;//往同一行環狀串列的下一個節點
    MatrixNode* availNext;//放進回收池時 串向「下一個備用節點」的指標
    MatrixNode(int r = 0, int c = 0, int v = 0, bool header = false) :row(r), col(c), value(v), isHeader(header), rowLink(this), colLink(this), availNext(nullptr) {//預設自己指自己形成環 回收指標先設空
    }
};
class Matrix {//稀疏矩陣類別
    friend istream& operator>>(istream& is, Matrix& m);//允許>>直接碰Matrix私有成員
    friend ostream& operator<<(ostream& os, const Matrix& m);//允許<<直接碰Matrix私有成員
public:
    Matrix();//預設建構子：建出 0x0 空矩陣
    Matrix(const Matrix& a);//複製建構子：用別的矩陣初始化新矩陣
    const Matrix& operator=(const Matrix& a);//指派運算子：把已存在的矩陣覆蓋成a
    ~Matrix();//解構子：離開作用域時把節點丟回回收池
    Matrix operator+(const Matrix& b) const;//加法
    Matrix operator-(const Matrix& b) const;//減法
    Matrix operator*(const Matrix& b) const;//乘法
    Matrix Transpose() const;//轉置（行列互換）
    int Rows() const;//取得列數
    int Cols() const;//取得行數
    int NonZeroCount() const;//取得非零元素個數
    static int AvailSize();//查詢回收池目前有幾個備用節點
    static void ReleaseAvail();//程式結束前真正把回收池節點delete掉
private:
    MatrixNode* headnode;//矩陣入口標頭 其rowLink指向維度節點(rows cols nnz)
    static MatrixNode* avail;//全域共用的回收池起點（單向鏈結串列）
    static MatrixNode* BorrowNode(int r = 0, int c = 0, int v = 0, bool header = false);//跟回收池借節點（沒有就new）
    static void ReturnNode(MatrixNode* node);//把用完的節點清乾淨並丟回回收池
    MatrixNode* DimNode() const;//取得存維度資訊的那個節點
    void InitEmpty(int rows, int cols);//建立空的標頭＋維度節點結構
    void RecycleAll();//把整張矩陣的所有節點都丟回回收池
    void RebuildFromTriples(int rows, int cols, const Triple* terms, int count);//用三元組陣列重建矩陣
    void CollectTriples(Triple*& outTerms, int& outCount) const;//把矩陣內容抓出來變成三元組陣列
    Matrix Combine(const Matrix& b, int sign) const;//加減法共用核心（sign=1 加 sign=-1 減）
};
MatrixNode* Matrix::avail = nullptr;//靜態成員必須在類別外初始化 一開始回收池是空的
MatrixNode* Matrix::BorrowNode(int r, int c, int v, bool header) {
    if (avail != nullptr) {//回收池還有備用節點就優先拿來用 省掉new的時間
        MatrixNode* node = avail;//抓出池子最前面那顆
        avail = avail->availNext;//池子起點往後移一格
        node->row = r;//重新填入列
        node->col = c;//重新填入行
        node->value = v;//重新填入值
        node->isHeader = header;//重新設定標頭旗標
        node->rowLink = node;//重設列指標為自環
        node->colLink = node;//重設欄指標為自環
        node->availNext = nullptr;//脫離回收池 清空回收鏈指標
        return node;//交出節點
    }
    return new MatrixNode(r, c, v, header);//池子空了才真的向作業系統要新記憶體
}
void Matrix::ReturnNode(MatrixNode* node) {
    if (node == nullptr) return;//空指標直接略過 避免當機
    node->row = 0;//順手清零 避免殘留舊資料
    node->col = 0;//清零
    node->value = 0;//清零
    node->isHeader = false;//重設旗標
    node->rowLink = nullptr;//斷開舊連結
    node->colLink = nullptr;//斷開舊連結
    node->availNext = avail;//串到目前回收池最前面
    avail = node;//更新回收池起點
}
int Matrix::AvailSize() {
    int count = 0;//計數器
    for (MatrixNode* cur = avail; cur != nullptr; cur = cur->availNext) {//走訪整個回收池
        ++count;//每看到一顆就加 1
    }
    return count;//回傳回收池節點總數
}
void Matrix::ReleaseAvail() {
    while (avail != nullptr) {//只要回收池還有節點
        MatrixNode* nxt = avail->availNext;//先記住下一個 免得delete後找不到
        delete avail;//真正釋放記憶體
        avail = nxt;//移動到下一個
    }
}
MatrixNode* Matrix::DimNode() const {
    return (headnode != nullptr) ? headnode->rowLink : nullptr;//維度節點掛在 headnode->rowLink
}
void Matrix::InitEmpty(int rows, int cols) {
    headnode = BorrowNode(0, 0, 0, true);//借出標頭節點
    MatrixNode* dim = BorrowNode(rows, cols, 0, false);//借出維度節點（存rows cols 非零數=0）
    headnode->rowLink = dim;//標頭連向維度節點
    headnode->colLink = headnode;//標頭欄指標自環
    dim->rowLink = headnode;//沒有元素時 維度節點繞回標頭
    dim->colLink = headnode;//同上 維持閉合
}
void Matrix::RecycleAll() {
    if (headnode == nullptr) return;//已經是空的就不用回收
    MatrixNode* dim = headnode->rowLink;//拿到維度節點
    if (dim != nullptr && dim != headnode) {//確認維度節點存在
        MatrixNode* cur = dim->rowLink;//從第一個元素節點開始
        while (cur != nullptr && cur != headnode) {//沿著主走訪鏈一路走到標頭為止
            MatrixNode* nxt = cur->rowLink;//先存下一個節點
            ReturnNode(cur);//把目前節點丟回回收池
            cur = nxt;//往前走
        }
        ReturnNode(dim);//回收維度節點
    }
    ReturnNode(headnode);//回收標頭節點
    headnode = nullptr;//標記這張矩陣已清空
}
void Matrix::RebuildFromTriples(int rows, int cols, const Triple* terms, int count) {
    RecycleAll();//先把原本矩陣的節點全部回收
    InitEmpty(rows, cols);//重新建好空的標頭與維度節點
    MatrixNode* dim = DimNode();//取得維度節點
    if (rows <= 0 || cols <= 0 || count <= 0 || terms == nullptr) {//維度不合法或沒非零元素
        if (dim != nullptr) dim->value = 0;//非零數設 0
        return;
    }
    MatrixNode** colTail = new MatrixNode * [cols];//記錄每一欄目前串到哪一顆節點（尾端指標陣列）
    for (int j = 0; j < cols; ++j) colTail[j] = dim;//每欄一開始都先接在 dim 後面
    MatrixNode* chainTail = dim;//主走訪鏈目前的尾端
    int validCount = 0;//實際塞進去的合法非零元素數量
    for (int k = 0; k < count; ++k) {//逐筆檢查傳進來的三元組
        int r = terms[k].row;//列
        int c = terms[k].col;//行
        int v = terms[k].value;//值
        if (v == 0 || r < 0 || r >= rows || c < 0 || c >= cols) continue;//0 或越界直接丟掉
        MatrixNode* node = BorrowNode(r, c, v, false);//借一顆新節點存這個非零元素
        node->rowLink = chainTail->rowLink;//插入主走訪鏈（依列 同列依欄的順序）
        chainTail->rowLink = node;//接上尾端
        chainTail = node;//更新主走訪鏈尾端
        MatrixNode* cPrev = colTail[c];//找出這一欄目前最後一個節點
        node->colLink = cPrev->colLink;//接進該欄的環狀串列
        cPrev->colLink = node;//更新前驅節點的 colLink
        colTail[c] = node;//更新這一欄的尾端
        ++validCount;//合法非零數 +1
    }
    dim->value = validCount;//把最終非零數量寫回維度節點
    delete[] colTail;//釋放暫存的欄位尾端陣列
}
void Matrix::CollectTriples(Triple*& outTerms, int& outCount) const {
    outCount = NonZeroCount();//先知道有幾個非零元素
    if (outCount <= 0) {//沒有元素就回傳空指標
        outTerms = nullptr;
        outCount = 0;
        return;
    }
    outTerms = new Triple[outCount];//配置剛好大小的陣列裝結果
    int idx = 0;//陣列寫入索引
    MatrixNode* dim = DimNode();//拿維度節點
    MatrixNode* cur = (dim != nullptr) ? dim->rowLink : nullptr;//第一個元素節點
    while (cur != nullptr && cur != headnode && idx < outCount) {//沿主走訪鏈抓出所有元素
        outTerms[idx++] = Triple(cur->row, cur->col, cur->value);//轉成 Triple 存起來
        cur = cur->rowLink;//移到下一個
    }
    outCount = idx;//記錄實際抓到的數量
}
Matrix::Matrix() : headnode(nullptr) {//預設建構子
    InitEmpty(0, 0);//建一個 0x0 空矩陣
}
Matrix::Matrix(const Matrix& a) : headnode(nullptr) {//複製建構子（深拷貝 避免共用同一批節點）
    InitEmpty(0, 0);//先初始化空結構
    Triple* terms = nullptr;//暫存 a 的元素
    int cnt = 0;//元素數量
    a.CollectTriples(terms, cnt);//從 a 抓出三元組
    RebuildFromTriples(a.Rows(), a.Cols(), terms, cnt);//用同樣資料重建自己的串列
    delete[] terms;//釋放暫存陣列
}
const Matrix& Matrix::operator=(const Matrix& a) {//指派運算子（深拷貝）
    if (this == &a) return *this;//自己指定給自己（A = A）直接略過 避免先回收再出事
    Triple* terms = nullptr;//暫存 a 的元素
    int cnt = 0;//元素數量
    a.CollectTriples(terms, cnt);//抓出 a 的資料
    RebuildFromTriples(a.Rows(), a.Cols(), terms, cnt);//回收舊資料並重建成 a 的內容
    delete[] terms;//釋放暫存陣列
    return *this;//支援串接寫法（A = B = C）
}
Matrix::~Matrix() {//解構子
    RecycleAll();//矩陣生命結束時把節點還給回收池
}
int Matrix::Rows() const {
    MatrixNode* d = DimNode();//拿維度節點
    return (d != nullptr) ? d->row : 0;//row 存的是列數
}
int Matrix::Cols() const {
    MatrixNode* d = DimNode();//拿維度節點
    return (d != nullptr) ? d->col : 0;//col 存的是行數
}
int Matrix::NonZeroCount() const {
    MatrixNode* d = DimNode();//拿維度節點
    return (d != nullptr) ? d->value : 0;//value 存的是非零元素個數
}
Matrix Matrix::Combine(const Matrix& b, int sign) const {//兩矩陣相加或相減（雙指標合併）
    Matrix ans;//準備放結果的矩陣
    if (Rows() != b.Rows() || Cols() != b.Cols()) return ans;//維度不同不能加減 回傳空矩陣
    Triple* aTerms = nullptr;//存 A 的非零元素
    Triple* bTerms = nullptr;//存 B 的非零元素
    int aCnt = 0, bCnt = 0;//各自數量
    CollectTriples(aTerms, aCnt);//取出 A
    b.CollectTriples(bTerms, bCnt);//取出 B
    Triple* merged = new Triple[aCnt + bCnt + 1];//合併後最多不會超過兩者相加
    int mCnt = 0, i = 0, j = 0;//mCnt 結果數；i 走 A；j 走 B
    while (i < aCnt && j < bCnt) {//兩邊都還有元素就比位置（先比 row 再比 col）
        if (aTerms[i].row < bTerms[j].row ||
            (aTerms[i].row == bTerms[j].row && aTerms[i].col < bTerms[j].col)) {
            merged[mCnt++] = aTerms[i++];//A 在前面 直接放 A
        }
        else if (bTerms[j].row < aTerms[i].row ||
            (aTerms[i].row == bTerms[j].row && bTerms[j].col < aTerms[i].col)) {
            merged[mCnt++] = Triple(bTerms[j].row, bTerms[j].col, sign * bTerms[j].value);//B 在前面 套正負號後放入
            ++j;
        }
        else {//同一格位置：把值相加（或相減）
            int sum = aTerms[i].value + sign * bTerms[j].value;
            if (sum != 0) merged[mCnt++] = Triple(aTerms[i].row, aTerms[i].col, sum);//抵銷成 0 就不存
            ++i;
            ++j;
        }
    }
    while (i < aCnt) merged[mCnt++] = aTerms[i++];//B 用完了 A 剩下的全補上
    while (j < bCnt) {//A 用完了 B 剩下的套正負號補上
        merged[mCnt++] = Triple(bTerms[j].row, bTerms[j].col, sign * bTerms[j].value);
        ++j;
    }
    ans.RebuildFromTriples(Rows(), Cols(), merged, mCnt);//用合併結果建出新矩陣
    delete[] merged;//釋放暫存陣列
    delete[] aTerms;
    delete[] bTerms;
    return ans;//回傳結果
}
Matrix Matrix::operator+(const Matrix& b) const { return Combine(b, 1); }//A + B
Matrix Matrix::operator-(const Matrix& b) const { return Combine(b, -1); }//A - B
Matrix Matrix::Transpose() const {//轉置矩陣（把 (r c v) 變成 (c r v)）
    Matrix ans;//結果矩陣
    int rDim = Rows();//原列數
    int cDim = Cols();//原行數
    int cnt = NonZeroCount();//非零元素數
    if (rDim <= 0 || cDim <= 0 || cnt <= 0) {//空矩陣或全零矩陣
        ans.RebuildFromTriples(cDim, rDim, nullptr, 0);//維度互換後回傳
        return ans;
    }
    Triple* src = nullptr;//原元素陣列
    int srcCnt = 0;
    CollectTriples(src, srcCnt);//抓出原元素
    Triple* dst = new Triple[srcCnt];//轉置後陣列
    int idx = 0;
    for (int c = 0; c < cDim; ++c) {//依原欄順序掃描 讓轉置後能按列排序
        for (int k = 0; k < srcCnt; ++k) {
            if (src[k].col == c) {
                dst[idx++] = Triple(src[k].col, src[k].row, src[k].value);//行列互換
            }
        }
    }
    ans.RebuildFromTriples(cDim, rDim, dst, idx);//重建轉置後的矩陣（維度變 cDim x rDim）
    delete[] dst;//釋放暫存
    delete[] src;
    return ans;
}
Matrix Matrix::operator*(const Matrix& b) const {//矩陣乘法 A * B
    Matrix ans;//結果矩陣
    if (Cols() != b.Rows()) return ans;//A 的行數必須等於 B 的列數 否則不能乘
    Triple* aTerms = nullptr;//A 的非零元素
    Triple* bTerms = nullptr;//B 的非零元素
    int aCnt = 0, bCnt = 0;
    CollectTriples(aTerms, aCnt);//抓出 A
    b.CollectTriples(bTerms, bCnt);//抓出 B
    int maxProd = aCnt * bCnt;//最糟情況每個配對都能相乘
    Triple* raw = (maxProd > 0) ? new Triple[maxProd] : nullptr;//存所有乘積項
    int rawCnt = 0;
    for (int i = 0; i < aCnt; ++i) {//兩兩配對
        for (int j = 0; j < bCnt; ++j) {
            if (aTerms[i].col == bTerms[j].row) {//A 的行 == B 的列 才代表可以相乘累加
                raw[rawCnt++] = Triple(aTerms[i].row, bTerms[j].col, aTerms[i].value * bTerms[j].value);
            }
        }
    }
    for (int i = 0; i < rawCnt; ++i) {//泡沫/選擇排序：把乘積項依 (row col) 排好
        for (int j = i + 1; j < rawCnt; ++j) {
            if (raw[j].row < raw[i].row ||
                (raw[j].row == raw[i].row && raw[j].col < raw[i].col)) {
                Triple tmp = raw[i];
                raw[i] = raw[j];
                raw[j] = tmp;
            }
        }
    }
    Triple* reduced = (rawCnt > 0) ? new Triple[rawCnt] : nullptr;//合併相同 (row col) 的乘積
    int redCnt = 0;
    for (int i = 0; i < rawCnt; ++i) {
        if (redCnt > 0 && reduced[redCnt - 1].row == raw[i].row &&
            reduced[redCnt - 1].col == raw[i].col) {
            reduced[redCnt - 1].value += raw[i].value;//同格直接累加
        }
        else {
            reduced[redCnt++] = raw[i];//新格子就新增一筆
        }
    }
    Triple* finalTerms = (redCnt > 0) ? new Triple[redCnt] : nullptr;//過濾掉加完剛好變 0 的項
    int finalCnt = 0;
    for (int i = 0; i < redCnt; ++i) {
        if (reduced[i].value != 0) finalTerms[finalCnt++] = reduced[i];
    }
    ans.RebuildFromTriples(Rows(), b.Cols(), finalTerms, finalCnt);//建出結果矩陣（維度 Rows x b.Cols）
    delete[] finalTerms;//依序釋放所有暫存陣列
    delete[] reduced;
    delete[] raw;
    delete[] bTerms;
    delete[] aTerms;
    return ans;
}
istream& operator>>(istream& is, Matrix& m) {//輸入運算子：讀 rows cols 再讀 r c v 遇到 -1 -1 0 停
    string line;
    int rDim = 0, cDim = 0;
    while (getline(is, line)) {//跳過空白行 找到第一組維度
        if (line.empty()) continue;
        istringstream iss(line);
        if (iss >> rDim >> cDim) break;
    }
    int cap = 16, cnt = 0;//動態陣列初始容量 16
    Triple* buf = new Triple[cap];
    while (getline(is, line)) {//逐行讀取三元組
        if (line.empty()) continue;
        istringstream iss(line);
        int r = 0, c = 0, v = 0;
        if (!(iss >> r >> c >> v)) break;//格式不對就停止
        if (r < 0 && c < 0) break;//看到 -1 -1 0 結束輸入
        if (v == 0) continue;//零值不存
        if (cnt == cap) {//空間滿了就倍增擴充
            cap *= 2;
            Triple* nextBuf = new Triple[cap];
            for (int i = 0; i < cnt; ++i) nextBuf[i] = buf[i];
            delete[] buf;
            buf = nextBuf;
        }
        buf[cnt++] = Triple(r, c, v);//存入緩衝區
    }
    m.RebuildFromTriples(rDim, cDim, buf, cnt);//轉成矩陣串列
    delete[] buf;//釋放緩衝區
    return is;//回傳串流以支援連續輸入
}
ostream& operator<<(ostream& os, const Matrix& m) {//輸出運算子：把稀疏矩陣還原成完整二維表格印出
    int rDim = m.Rows();
    int cDim = m.Cols();
    if (rDim <= 0 || cDim <= 0) return os;
    Triple* terms = nullptr;
    int cnt = 0;
    m.CollectTriples(terms, cnt);//抓出所有非零元素（已按 row col 排好）
    int idx = 0;//指向目前還沒印到的非零元素
    for (int r = 0; r < rDim; ++r) {//逐列
        for (int c = 0; c < cDim; ++c) {//逐行
            if (idx < cnt && terms[idx].row == r && terms[idx].col == c) {
                os << terms[idx].value;//這格有非零值就印出來
                ++idx;
            }
            else {
                os << 0;//沒存到的地方補 0
            }
            if (c + 1 < cDim) os << ' ';
        }
        os << '\n';
    }
    delete[] terms;
    return os;
}
static bool LoadMatrixFromFile(const char* filename, Matrix& m) {//嘗試從檔案讀矩陣
    ifstream fin(filename);//開檔
    if (!fin.is_open()) return false;//開不起來就回傳 false 交給使用者手打
    fin >> m;//呼叫上面的 operator>>
    return true;
}
static void PrintMenu() {
    cout << "\n1. (A + B)\n"
        << "2. (A - B)\n"
        << "3. (A * B)\n"
        << "4. Transpose\n"
        << "5. Show A and B\n"
        << "0. Exit\n"
        << "Choose: ";
}
int main() {
    {//刻意用大括號包住 A B 讓它們在離開前先呼叫解構子把節點丟回回收池
        Matrix A, B;
        if (!LoadMatrixFromFile("A.txt", A)) {
            cout << "Input A (rows cols then r c v end with -1 -1 0):\n";
            cin >> A;
        }
        if (!LoadMatrixFromFile("B.txt", B)) {
            cout << "Input B (rows cols then r c v end with -1 -1 0):\n";
            cin >> B;
        }
        int choice = -1;
        do {
            PrintMenu();
            if (!(cin >> choice)) {//如果使用者亂打非數字
                cin.clear();//清除錯誤狀態
                cin.ignore(10000, '\n');//丟掉整行垃圾輸入
                continue;
            }
            cout << '\n';
            switch (choice) {
            case 1:
                if (A.Rows() != B.Rows() || A.Cols() != B.Cols()) {
                    cout << "Dimension mismatch\n";//加法維度不合
                }
                else {
                    cout << (A + B);
                }
                break;
            case 2:
                if (A.Rows() != B.Rows() || A.Cols() != B.Cols()) {
                    cout << "Dimension mismatch\n";//減法維度不合
                }
                else {
                    cout << (A - B);
                }
                break;
            case 3:
                if (A.Cols() != B.Rows()) {
                    cout << "Dimension mismatch\n";//乘法維度不合
                }
                else {
                    cout << (A * B);
                }
                break;
            case 4:
                cout << A.Transpose();
                break;
            case 5:
                cout << A << '\n' << B;
                break;
            case 0:
                break;
            default:
                cout << "Invalid choice\n";
                break;
            }
        } while (choice != 0);
    }//A B 在這裡解構 節點全部回到 avail
    Matrix::ReleaseAvail();//程式最後真正釋放回收池裡所有節點 避免記憶體洩漏
    return 0;
}
```
## 效能分析
設A有N項,B有M項<br>
|函式      |          時間複雜度        |額外空間    |
|---|---|---|
|複製建構子、operator=  |O(N)   |O(N)      |
|解構子（~Matrix()）    |O(N)   |O(1)      |
|BorrowNode、ReturnNode|O(1)   |O(1)      |
|AvailSize()           |O(K)   |O(1)       |
|ReleaseAvail()        |O(K)   |O(1)       |
|BorrowNode、ReturnNode|O(1)    |O(1)    |
|operator>>            |最佳 O(N)、最差 O(N^2)（視緩衝擴充次數）|O(N)     |
|operator<<            |O(r_A \cdot c_A + N)|O(N)      |
|operator+、operator-  |O(N+M)            |O(N+M)     |
|Transpose()           |O(c_A \cdot N)    |O(N)       |
|operator*  |最差O(N^2 M^2)                |O(NM)       |

## 說明
BorrowNode 與 ReturnNode（Available List）:只做幾個指標調整,時間與額外空間都是O(1),能減少重複new與delete的次數<br>
operator+、operator- :兩邊非零項都依 (row, col) 排好,用兩個索引同步合併,同座標相加或相減後變 0 就不保留,最後重建結果矩陣<br>
Transpose():先蒐集非零項再依欄位掃描翻轉成 (col, row, value),因為沒有像課本多標頭那樣直接跳各欄表頭,所以多了掃描成本<br>
operator*:先配對符合A.col == B.row 的項次相乘,再用雙層迴圈依 (row, col) 排序、合併同座標並濾掉0,矩陣變大時會比課本多標頭走法慢很多<br>
解構子與回收池:解構時沿著主走訪鏈把節點連同維度節點與headnode還給avail,所以是O(N),最後在main()外層呼叫ReleaseAvail()才真正delete<br>

## 測試與驗證
### 測試案例
|測試目的|A輸入|B輸入|預期結果|
|---|---|---|---|
|基本加減乘與轉置|3 3,(0,1)=4,(1,1)=7,(1,2)=3,(2,1)=4|3 3,(0,0)=1,(0,1)=3,(1,2)=3,(2,1)=4|A+B、A-B、A*B、A^T皆符合手算,補0對齊|
|同座標相減抵消成0|3 3,含(1,2)=3,(2,1)=4|3 3,含(1,2)=3,(2,1)=4|A-B對應位置為0,不會殘留非零節點|
|維度不合防呆|5 4|3 3|選 1、2、3 顯示 Dimension mismatch,不當機|
|空矩陣／全零矩陣|0 0 或全 0|0 0 或全 0|輸出全0或不崩潰,回收池正常|
|複製建構與自我指派|任意有效矩陣|任意有效矩陣|copy(A)、assign = B、assign = assign 內容正確且不雙重釋放|

### 輸入與輸出
```
Input A (rows cols, then r c v, end with -1 -1 0):
3 3
0 1 4
1 1 7
1 2 3
2 1 4
-1 -1 0
Input B (rows cols, then r c v, end with -1 -1 0):
3 3
0 0 1
0 1 3
1 2 3
2 1 4
-1 -1 0

1. (A + B)
2. (A - B)
3. (A * B)
4. Transpose
5. Show A and B
0. Exit
Choose: 1

1 7 0
0 7 6
0 8 0
```
### Available-space list 測試(證明節點回收池(avail)有在重複利用、最後也有歸還給作業系統)
測試方式:在main()的{ Matrix A, B; ... }離開後、呼叫Matrix::ReleaseAvail()前印出Matrix::AvailSize(),呼叫後再印一次<br>
預期現象:離開作用域時AvailSize() > 0（代表 A、B 與運算暫存矩陣的節點都有被解構子推回回收池,ReleaseAvail()執行後歸零,代表沒有漏掉釋放<br>

### 效能測試
一般作業用的小矩陣(如3*3、5*4 或數十個非零項以內),執行速度體感上都是瞬間完成,如果放到高密度矩陣,operator* 的排序與合併會是最先變慢的地方<br>

### 心得討論
這次稀疏矩陣作業老實說剛開始看到題目很多英文就頭痛,而且那個要用什麼環狀鏈結串列去接,
還有那個共用標頭,後來我先翻課本第四章那邊的那個矩陣程式先當參考再加上問ai,
東拼西湊才湊出這個作業的我還把我可能忘記或是不會或看不懂的程式後面都標上註解,總而言之希望期末結束能看到我資料結構有過(T_T)<br>
