%% File 선택
clear %이전에 설정한 변수를 다른 작업에 방해를 주기 때문에 해준다.
m = 1; 
%% FASTQ 읽어오기
if m == 1 %==조건문으로서 같다
    [~,S1,~] = fastqread('1_1.fastq'); %fastqread는 fqstq file을 읽는 기능, 외부에서 파일을 불러올 때 ''을 사용한다.
    [~,S2,~] = fastqread('1_2.fastq'); %fastq file header, sequence, qulity score 세개의 형태로 이루어 진다. ~는 생략한다는 표시.명령창에서 불러오는 것은 ctrl+c
elseif m == 2
    [~,S7,~] = fastqread('2_1.fastq');
    [~,S8,~] = fastqread('2_2.fastq');
elseif m == 3
    [~,S11,~] = fastqread('3_1.fastq');
    [~,S12,~] = fastqread('3_2.fastq');
elseif m == 4
    [~,S13,~] = fastqread('4_1.fastq');
    [~,S14,~] = fastqread('4_2.fastq');
elseif m == 5
    [~,S15,~] = fastqread('5_1.fastq');
    [~,S16,~] = fastqread('5_2.fastq');
elseif m == 6
    [~,S17,~] = fastqread('6_1.fastq');
    [~,S18,~] = fastqread('6_2.fastq');
end
%% %원본이랑 비교하기 위해서 정보를 간단하게 정리한 것
file1 = 'TTCGTTCGTCGTTGATTGGTGCGCTCACGGCAGTCGACAATCGATTAGTAACAAACGGAGCCATGAGTTTGTTCCTCAGCCGATGAAATTCCAATTTGCACTAGTGGTCCCCGGACCTTGTACCATCCGTTTGACTGGCTGTCCATAGCCTTGTTCGTCGGCGATGGTCACTCCATTATTCGCGCGGAAACGTAGTGAAGGTA';
file2 = 'GTCCAGGCAAAGATCCAGTTAAGTGGTCTATAGTTGTTTAACGACAATTGTTTCTATACCCCTGACACCACCGTTAGGCTAAAGTGTACCGCATCCTTATTCGAGCAAACCAGCAGCGAATTCCCCGGATACTCTGGTGCAAGCCAATGAAATGTATTTCCTTCGGTGCTCCTTGCCATCGACTCTTCATAGTTACTCACTTTCGACAACGGTCTGGTTT';
file3 = 'ATCCTGCAAACGCATTTCCTACGCCATCGACTCTTGATGCTTGTTCGAAGTTGCTTGATCCTCTCGGGAATGCCTTTCCGAAGTTTCCATACCGCATCCTTATTCGAGCAAACCAGCAGCGAATTCCCCGGATACTCTGGTGCAAGCCAATGAAAAGCCTTGTGTCCATCAATCCTCGCCATCGACGATCCATTAGATTGTGCGCTATGGTTTGGCTAAT';
file4 = 'TAGCCTCCAGAATGAAACGGAAGTTCTGAACTCTACCTTCTATACTCACCATAATCTATGGTATACTCTAGTGTTGTTCAAGCCAAACCGTGTGTAGAAGAGTTTAGCCACCTGGTAACAGAGATTCCTGGTAAGGCCAATTCGCGGTTATTCTGTCCATAGCCTTGTTCGTCGGCGATGGTCACTCCATTATTCGCGCGGAAACGTAGTGAAGGTA';
file5 = 'TTCGTTCGTCGTTGATTGGTGCGCTCACGGCAGTCGACAATCGATTAGTAACAAACGGAGCCATGAGTTTGTTCCTCAGCCGATGAAATTCCAATTTGCACTAGTGGTCCCCGGACCTTGTACCATCCGTTTGACTGGCTGTCCATAGCCTTGTTCGTCGGCGATGGTCACTCCATTATTCGCGCGGAAACGTAGTGAAGGTATGTATTTCCTTCGGTGCTCCTTGCCATCGACTCTTCATAGTTACTCACTTTCGACAACGGTCTGGTTT';
file6 = 'TTCGTTCGTCGTTGATTGGTGCGCTCACGGCAGTCGACAATCGATTAGTAACAAACGGAGCCATGAGTTTGTTCCTCAGCCGATGAAATTCCAATTTGCACTAGTGGTCCCCGGACCTTGTACCATCCGTTTGACTGGCAAGATTGTGGACGATTGGCAAAAATTAGTAGAAAAACCGAACTCGGAATTCCCCCCCCCGTTAGTTTGCAATGTTTCCGTCGGTTTCTGTCCATAGCCTTGTTCGTCGGCGATGGTCACTCCATTATTCGCGCGGAAACGTAGTGAAGGTA';
file6_1 = 'TTCGTTCGTCGTTGATTGGTGCGCTCACGGCAGTCGACAATCGATTAGTAACAAACGGAGCCATGAGTTTGTTCCTCAGCCGATGAAATTCCAATTTGCACTAGTGGTCCCCGGACCTTGTACCATCCGTTTGACTGGCAAGATTGTGGACGATTGGCAAAAATTAGTAGAAAAACCGAACTCGGAATTCCCCCCCCCGTTAGTTTGCAATGTTTCCGTCGGTTTTGTATTTCCTTCGGTGCTCCTTGCCATCGACTCTTCATAGTTACTCACTTTCGACAACGGTCTGGTTT';
file6_2 = 'TTCGTTCGTCGTTGATTGGTGCGCTCACGGCAGTCGACAATCGATTAGTAACAAACGGAGCCATGAGTTTGTTCCTCAGCCGATGAAATTCCAATTTGCACTAGTGGTCCCCGGACCTTGTACCATCCGTTTGACTGGCAAGATTGTGGACGATTGGCAAAAATTAGTAGAAAAACCGAACTCGGAATTCCCCCCCCCGTTAGTTTGCAATGTTTCCGTCGGTTTAGCCTTGTGTCCATCAATCCTCGCCATCGACGATCCATTAGATTGTGCGCTATGGTTTGGCTAAT';

% 1. DNAdata Stores Apple
% 2. J.W Likes Orange
% 3. F.C Likes Grape
% 4. J.V.N Has Apple
% 5. DNAdata Stores Apple Orange
% 6. DNAdata Stores Parallelly [Apple, Orange, Grape]
BPsz1 = 203;
BPsz2 = 220;
BPsz3 = 220;
BPsz4 = 217;
BPsz5 = 271;
BPsz6_1 = 290;
BPsz6_2 = 293;
BPsz6_3 = 293;

DNAdata = 'TTCGTTCGTCGTTGATTGGTGCGCTCACGGCAGTCGACAATCGATTAGTAACAAACGGAGCCATGAGTTTGT';
DNAdataPrimers = [{DNAdata(1:20)} {DNAdata(end-19:end)}];
Stores = 'TCCTCAGCCGATGAAATTCCAATTTGCACTAGTGGTCCCCGGACCTTGTACCATCCGTTTGACTGG';
StoresPrimers = [{Stores(1:20)} {Stores(end-19:end)}];
Apple = 'CTGTCCATAGCCTTGTTCGTCGGCGATGGTCACTCCATTATTCGCGCGGAAACGTAGTGAAGGTA';
ApplePrimers = [{Apple(1:20)} {Apple(end-19:end)}];
J_W = 'GTCCAGGCAAAGATCCAGTTAAGTGGTCTATAGTTGTTTAACGACAATTGTTTCTATACCCCTGACACCACCGTTAGGCTAAAGTG';
J_WPrimers = [{J_W(1:20)} {J_W(end-19:end)}];
Likes = 'TACCGCATCCTTATTCGAGCAAACCAGCAGCGAATTCCCCGGATACTCTGGTGCAAGCCAATGAAA';
LikesPrimers = [{Likes(1:20)} {Likes(end-19:end)}];
Orange = 'TGTATTTCCTTCGGTGCTCCTTGCCATCGACTCTTCATAGTTACTCACTTTCGACAACGGTCTGGTTT';
OrangePrimers = [{Orange(1:20)} {Orange(end-19:end)}];
F_C = 'ATCCTGCAAACGCATTTCCTACGCCATCGACTCTTGATGCTTGTTCGAAGTTGCTTGATCCTCTCGGGAATGCCTTTCCGAAGTTTCCA';
F_CPrimers = [{F_C(1:20)} {F_C(end-19:end)}];
Grape = 'AGCCTTGTGTCCATCAATCCTCGCCATCGACGATCCATTAGATTGTGCGCTATGGTTTGGCTAAT';
GrapePrimers = [{Grape(1:20)} {Grape(end-19:end)}];
J_V_N = 'TAGCCTCCAGAATGAAACGGAAGTTCTGAACTCTACCTTCTATACTCACCATAATCTATGGTATACTCTAGTGTTGTTCAAGCCAAACCGTGTGTA';
J_V_NPrimers = [{J_V_N(1:20)} {J_V_N(end-19:end)}];
Has = 'GAAGAGTTTAGCCACCTGGTAACAGAGATTCCTGGTAAGGCCAATTCGCGGTTATT';
HasPrimers = [{Has(1:20)} {Has(end-19:end)}];
Parallelly = 'CAAGATTGTGGACGATTGGCAAAAATTAGTAGAAAAACCGAACTCGGAATTCCCCCCCCCGTTAGTTTGCAATGTTTCCGTCGGTTT';
ParallellyPrimers = [{Parallelly(1:20)} {Parallelly(end-19:end)}];
%% file 1
if m == 1
TS1 = [S1 S2]; % 정방향 역방향 합치는것 ->합칠 때 순서대로? 나열 되는 건가오?
%여기서는 3'-5'으로 나타낸 결과를 5'-3'으로 읽어주기 위해 필요한 과정
Reverse = ApplePrimers{2}; 
A_F = strfind(Reverse,'A'); %strfind라는 것은 어떤 문자에서 원하는 문자를 찾는 것.
T_F = strfind(Reverse,'T');
G_F = strfind(Reverse,'G');
C_F = strfind(Reverse,'C');
S_comp = Reverse; %S_comp는 complimetary DNA로 바꿔주기 위한 이름
S_comp(A_F) = 'T';
S_comp(T_F) = 'A';
S_comp(G_F) = 'C';
S_comp(C_F) = 'G';
rev = flip(S_comp);%flip은 순서를 뒤집는 것을 의미한다.

S = cell(1,length(TS1));
for a = 1 : length(TS1) %작업공간에서 double이라고 표기된 이유는?
    if sum(TS1{a}(1:length(rev)) == rev) >= length(rev)-2 %
        Reverse = TS1{a}(1:BPsz1);
        A_F = strfind(Reverse,'A');
        T_F = strfind(Reverse,'T');
        G_F = strfind(Reverse,'G');
        C_F = strfind(Reverse,'C');
        S_comp = Reverse;
        S_comp(A_F) = 'T';
        S_comp(T_F) = 'A';
        S_comp(G_F) = 'C';
        S_comp(C_F) = 'G';
        S{a} = flip(S_comp);
    else
        S{a} = TS1{a}(1:BPsz1);
    end
end

A = zeros(length(S),1);%zeros는 cell과 비슷한건데 0*0이 아닌 0으로 표현
for a = 1 : length(S)
    if sum(S{a}(BPsz1-19:BPsz1) == file1(end-19:end)) >= 15
        A(a) = 1;
    end
end
"Same Length: " +sum(A)

T = cell(length(S),1); % 빈 셀 생성
for a = 1 : length(S)
    if sum(S{a}(1:20) == DNAdataPrimers{1}) >= 18 % 단어 F primer 비교, 18개 이상 일치하면 저장
        T{a} = S{a};
    end
end
Tempty = ~cellfun('isempty',T);
TT = T(Tempty); % 프라이머 분류 시퀀스
%% primer 비교
R1 = cell(length(TT),3); % 빈 셀 생성 (세 줄)%primer만 확인했으니깐 단어별로 합성이 잘 되었는지 확인 하기 위해서 진행.
for b = 1 : length(TT)
    for c = 40 : length(TT{1})%reverse primer를 찾기 위해서 21부터 찾는 것은 의미가 없으니 40부터 시작
        if sum(TT{b}(c-19:c) == DNAdataPrimers{2}) >= 18 % 단어 R primer 비교
            R1{b,1} = TT{b}(1:c); % 첫번째 셀에 저장
            break
        end
    end
    for d = 60 : length(TT{1})
        if sum(TT{b}(d-19:d) == StoresPrimers{1}) >= 18 % 단어 F primer 비교
            for e = 80 : length(TT{1})
                if sum(TT{b}(e-19:e) == StoresPrimers{2}) >= 18 % 단어 R primer 비교
                    R1{b,2} = TT{b}(d-19:e); % 두번째 셀에 저장
                break
                end
            end
        end
    end
    for f = 100 : length(TT{1})
        if sum(TT{b}(f-19:f) == ApplePrimers{1}) >= 18 % 단어 비교
            for g = 80 : length(TT{1})
                if sum(TT{b}(g-19:g) == ApplePrimers{2}) >= 18 % 단어 비교
                    R1{b,3} = TT{b}(f-19:g); % 세번째 셀에 저장
                break
                end
            end
        end
    end
end

R1fun = ~cellfun('isempty',R1);
QW = cell(length(R1fun),1); % 세 셀에 단어별로 저장된 변수

for a = 1 : size(R1fun,1)
    if sum(R1fun(a,:)) == 3 % 세 단어가 전부 존재하는 것 분류
        QW{a,:} = R1fun(a,:);
    end
end       
QWempty = ~cellfun('isempty',QW);
QQW1 = QW(QWempty);  % 세 단어 존재하는 것 개수
length(QQW1)
%% file 1 Perfect Matching (단어만)
Y = zeros(length(R1),3);
Z = zeros(length(R1),3);
for a = 1 : length(R1)
    for b = 1 : 3
        if length(R1{a,b}) == length(DNAdata)
            Z(a,1) = 1;
            if sum(R1{a,b}(21:end-20) == DNAdata(21:end-20)) >= length(DNAdata) - 40-2 % 일치를 찾는다면 >= 부분을 ==로 바꾸고 -2를 없애야함 
                Y(a,1) = 1;
            end
        end
        if length(R1{a,b}) == length(Stores)
            Z(a,2) = 1;
            if sum(R1{a,b}(21:end-20) == Stores(21:end-20)) >= length(Stores) - 40-2
                Y(a,2) = 1;
            end
        end
        if length(R1{a,b}) == length(Apple)
            Z(a,3) = 1;
            if sum(R1{a,b}(21:end-20) == Apple(21:end-20)) >= length(Apple) - 40 -2
                Y(a,3) = 1;
            end
        end
    end
end

ZL = zeros(length(Z),1);
for c = 1 : length(Z)
    if sum(Z(c,:)) == 3
        ZL(c) = 1;
    end
end
sum(ZL)

X = zeros(length(Y),1);
for c = 1 : length(Y)
    if sum(Y(c,:)) == 3
        X(c) = 1;
    end
end
sum(X)
%% Sample 1 ECC
R1fun = ~cellfun('isempty',R1); % 불러온 서열의 빈 셀만 확인
F1 = cell(length(R1),1); % 빈 셀 생성
for a = 1 : length(R1)
    if sum(R1fun(a,:)) == 3 % 단어가 전부 있는 것들 따로 저장
        F1{a,1} = R1{a,1};
        F1{a,2} = R1{a,2};
        F1{a,3} = R1{a,3};
    end
end
F1empty = ~cellfun('isempty',F1);
Z1 = F1(F1empty);
Z1 = reshape(Z1,[numel(Z1)/3 3]); % 단어가 전부 존재하는 변수

M = zeros(length(Z1),3); % 빈 행렬 생성, 3줄
for a = 1 : length(Z1)
    for b = 1 : 3 % 단어 개수 따라서
        clear J I % 무조건 필요
        if length(Z1{a,b}) > 60 % 길이가 터무니 없이 작은것들 제외
            I = Z1{a,b}(21:end-20); % 데이터 부분만 가져오기
            if ~contains(I,'N') % Null값이 있는것 제외
                d = {'00','01','10','11'};
                for r = 1 : size(I,1)
                    [~,x] = ismember(I(r,:),'GACT');
                    chr_out = cell2mat(d(x));
                    J(r,:) = chr_out-'0'; % 이진수로 디코딩
                end
                
                if (b == 1) || (b == 3)
                    if rem(length(J),7) <= 1 % 단어 길이 맞춰주기
                        if rem(length(J),7) ~= 0 % 홀수이면서 끝값이 0이면
                            J = J(1:end-1); % 인코딩에서 추가했던 값 제거
                        end

                        J = reshape(J,[7 length(J)/7])'; % 행렬 생성
                        K = bi2de(J)'; % 십진수화

                        n = length(K);
                        k = n-2;
                        m = length(de2bi(max(J)));
                        rsK = gf(K,m); 
                        [code,cnumerr] = rsdec(rsK,n,k); % RS decoding, ECC

                        code = code.x;
                        if b == 1
                            if length(char(code)) ==  length('DNAdata') % 복원된 것 길이 비교
                                if sum((char(code) == 'DNAdata')) == length('DNAdata') % 일치도 비교
                                    M(a,1) = 1;
                                end
                            end
                        elseif b == 3
                            if length(char(code)) ==  length('Apple')
                                if sum((char(code) == 'Apple')) == length('Apple')
                                    M(a,3) = 1;
                                end
                            end
                        end
                    end
                end
                    
                if b == 2 % 단어 ECC 비교 부분
                    if length(Z1{a,b}(21:end-20)) == length(Stores(21:end-20)) % 간단한 데이터 비교
                        if sum(Z1{a,b}(21:end-20) == Stores(21:end-20)) >= length(Stores(21:end-20)) - 1 % 일치도 비교
                            M(a,2) = 1;
                        end
                    end
                end
            end
        end
    end
end
for c = 1 : length(M)
    if sum(M(c,:)) ~= 3
        M(c,:) = [0 0 0];
    end
end
sum(M)
%% file 2
elseif m == 2
TS1 = [S7 S8];

Reverse = OrangePrimers{2};
A_F = strfind(Reverse,'A');
T_F = strfind(Reverse,'T');
G_F = strfind(Reverse,'G');
C_F = strfind(Reverse,'C');
S_comp = Reverse;
S_comp(A_F) = 'T';
S_comp(T_F) = 'A';
S_comp(G_F) = 'C';
S_comp(C_F) = 'G';
rev = flip(S_comp);

S = cell(1,length(TS1));
for a = 1 : length(TS1)
    if sum(TS1{a}(1:length(rev)) == rev) >= length(rev)-2
        Reverse = TS1{a}(1:BPsz2);
        A_F = strfind(Reverse,'A');
        T_F = strfind(Reverse,'T');
        G_F = strfind(Reverse,'G');
        C_F = strfind(Reverse,'C');
        S_comp = Reverse;
        S_comp(A_F) = 'T';
        S_comp(T_F) = 'A';
        S_comp(G_F) = 'C';
        S_comp(C_F) = 'G';
        S{a} = flip(S_comp);
    else
        S{a} = TS1{a}(1:BPsz2);
    end
end

% A = zeros(length(S),1);
% for a = 1 : length(S)
%     if sum(S{a}(BPsz2-19:BPsz2) == file2(end-19:end)) >= 15
%         A(a) = 1;
%     end
% end
% "Same Length: " +sum(A)


T = cell(length(S),1); % 빈 셀 생성
for a = 1 : length(S)
    if sum(S{a}(1:20) == J_WPrimers{1}) >= 18 % 단어 F primer 비교, 18개 이상 일치하면 저장
        T{a} = S{a};
    end
end
Tempty = ~cellfun('isempty',T);
TT = T(Tempty); % 프라이머 분류 시퀀스
%% primer 비교
R1 = cell(length(TT),3);
for b = 1 : length(TT)
    for c = 40 : length(TT{1})
        if sum(TT{b}(c-19:c) == J_WPrimers{2}) >= 18
            R1{b,1} = TT{b}(1:c);
            break
        end
    end
    for d = 60 : length(TT{1})
        if sum(TT{b}(d-19:d) == LikesPrimers{1}) >= 18
            for e = 80 : length(TT{1})
                if sum(TT{b}(e-19:e) == LikesPrimers{2}) >= 18
                    R1{b,2} = TT{b}(d-19:e);
                break
                end
            end
        end
    end
    for f = 100 : length(TT{1})
        if sum(TT{b}(f-19:f) == OrangePrimers{1}) >= 18
            for g = 80 : length(TT{1})
                if sum(TT{b}(g-19:g) == OrangePrimers{2}) >= 18
                    R1{b,3} = TT{b}(f-19:g);
                break
                end
            end
        end
    end
end

R1fun = ~cellfun('isempty',R1);
QW = cell(length(R1fun),1);
for a = 1 : size(R1fun,1)
    if sum(R1fun(a,:)) == 3
        QW{a,:} = R1fun(a,:);
    end
end       
QWempty = ~cellfun('isempty',QW);
QQW2 = QW(QWempty);  
length(QQW2)
%% file 2 Perfect Matching (단어만)
Y = zeros(length(R1),3);
Z = zeros(length(R1),3);
for a = 1 : length(R1)
    for b = 1 : 3
        if length(R1{a,b}) == length(J_W)
            Z(a,1) = 1;
            if sum(R1{a,b}(21:end-20) == J_W(21:end-20)) >= length(J_W) - 40-2
                Y(a,1) = 1;
            end
        end
        if length(R1{a,b}) == length(Likes)
            Z(a,2) = 1;
            if sum(R1{a,b}(21:end-20) == Likes(21:end-20)) >= length(Likes) - 40-2
                Y(a,2) = 1;
            end
        end
        if length(R1{a,b}) == length(Orange)
            Z(a,3) = 1;
            if sum(R1{a,b}(21:end-20) == Orange(21:end-20)) >= length(Orange) - 40-2
                Y(a,3) = 1;
            end
        end
    end
end

ZL = zeros(length(Z),1);
for c = 1 : length(Z)
    if sum(Z(c,:)) == 3
        ZL(c) = 1;
    end
end
sum(ZL)

X = zeros(length(Y),1);
for c = 1 : length(Y)
    if sum(Y(c,:)) == 3
        X(c) = 1;
    end
end
sum(X)
%% file 2 ECC
R1fun = ~cellfun('isempty',R1);
F1 = cell(length(R1),1);
for a = 1 : length(R1)
    if sum(R1fun(a,:)) == 3
        F1{a,1} = R1{a,1};
        F1{a,2} = R1{a,2};
        F1{a,3} = R1{a,3};
    end
end
F1empty = ~cellfun('isempty',F1);
Z1 = F1(F1empty);
Z1 = reshape(Z1,[numel(Z1)/3 3]);

M = zeros(length(Z1),3);
for a = 1 : length(Z1)
    for b = 1 : 3
        clear J I
        if length(Z1{a,b}) > 60
            I = Z1{a,b}(21:end-20);
            if ~contains(I,'N')
                d = {'00','01','10','11'};
                for r = 1 : size(I,1)
                    [~,x] = ismember(I(r,:),'GACT');
                    chr_out = cell2mat(d(x));
                    J(r,:) = chr_out-'0';
                end
                
                if (b == 1) || (b == 3)
                    if rem(length(J),7) <= 1
                        if rem(length(J),7) ~= 0
                            J = J(1:end-1);
                        end

                        J = reshape(J,[7 length(J)/7])';
                        K = bi2de(J)';

                        n = length(K);
                        k = n-2;
                        m = length(de2bi(max(J)));
                        rsK = gf(K,m);
                        [code,cnumerr] = rsdec(rsK,n,k);

                        code = code.x;
                        if b == 1
                            if length(char(code)) ==  length('JamesWatson')
                                if sum((char(code) == 'JamesWatson')) == length('JamesWatson')
                                    M(a,1) = 1;
                                end
                            end
                        elseif b == 3
                            if length(char(code)) ==  length('Orange')
                                if sum((char(code) == 'Orange')) == length('Orange')
                                    M(a,3) = 1;
                                end
                            end
                        end
                    end
                end
                    
                if b == 2
                    if length(Z1{a,b}(21:end-20)) == length(Likes(21:end-20))
                        if sum(Z1{a,b}(21:end-20) == Likes(21:end-20)) >= length(Likes(21:end-20)) - 1
                            M(a,2) = 1;
                        end
                    end
                end
            end
        end
    end
end
for c = 1 : length(M)
    if sum(M(c,:)) ~= 3
        M(c,:) = [0 0 0];
    end
end
sum(M)
%% file 3
elseif m == 3
TS1 = [S11 S12];
Reverse = GrapePrimers{2};
A_F = strfind(Reverse,'A');
T_F = strfind(Reverse,'T');
G_F = strfind(Reverse,'G');
C_F = strfind(Reverse,'C');
S_comp = Reverse;
S_comp(A_F) = 'T';
S_comp(T_F) = 'A';
S_comp(G_F) = 'C';
S_comp(C_F) = 'G';
rev = flip(S_comp);

S = cell(1,length(TS1));
for a = 1 : length(TS1)
    if sum(TS1{a}(1:length(rev)) == rev) >= length(rev)-2
        Reverse = TS1{a}(1:BPsz3);
        A_F = strfind(Reverse,'A');
        T_F = strfind(Reverse,'T');
        G_F = strfind(Reverse,'G');
        C_F = strfind(Reverse,'C');
        S_comp = Reverse;
        S_comp(A_F) = 'T';
        S_comp(T_F) = 'A';
        S_comp(G_F) = 'C';
        S_comp(C_F) = 'G';
        S{a} = flip(S_comp);
    else
        S{a} = TS1{a}(1:BPsz3);
    end
end
T = cell(length(S),1); % 빈 셀 생성
for a = 1 : length(S)
    if sum(S{a}(1:20) == F_CPrimers{1}) >= 18 % 단어 F primer 비교, 18개 이상 일치하면 저장
        T{a} = S{a};
    end
end
Tempty = ~cellfun('isempty',T);
TT = T(Tempty); % 프라이머 분류 시퀀스
%%
R1 = cell(length(TT),3);
for b = 1 : length(TT)
    for c = 40 : length(TT{1})
        if sum(TT{b}(c-19:c) == F_CPrimers{2}) >= 18
            R1{b,1} = TT{b}(1:c);
            break
        end
    end
    for d = 60 : length(TT{1})
        if sum(TT{b}(d-19:d) == LikesPrimers{1}) >= 18
            for e = 80 : length(TT{1})
                if sum(TT{b}(e-19:e) == LikesPrimers{2}) >= 18
                    R1{b,2} = TT{b}(d-19:e);
                break
                end
            end
        end
    end
    for f = 100 : length(TT{1})
        if sum(TT{b}(f-19:f) == GrapePrimers{1}) >= 18
            for g = 80 : length(TT{1})
                if sum(TT{b}(g-19:g) == GrapePrimers{2}) >= 18
                    R1{b,3} = TT{b}(f-19:g);
                break
                end
            end
        end
    end
end

R1fun = ~cellfun('isempty',R1);
QW = cell(length(R1fun),1);
for a = 1 : size(R1fun,1)
    if sum(R1fun(a,:)) == 3
        QW{a,:} = R1fun(a,:);
    end
end       
QWempty = ~cellfun('isempty',QW);
QQW3 = QW(QWempty);  
length(QQW3)
%% file 3 Perfect Matching (단어만)
Y = zeros(length(R1),3);
Z = zeros(length(R1),3);
for a = 1 : length(R1)
    for b = 1 : 3
        if length(R1{a,b}) == length(F_C)
            Z(a,1) = 1;
            if sum(R1{a,b}(21:end-20) == F_C(21:end-20)) >= length(F_C) - 40 -2
                Y(a,1) = 1;
            end
        end
        if length(R1{a,b}) == length(Likes)
            Z(a,2) = 1;
            if sum(R1{a,b}(21:end-20) == Likes(21:end-20)) >= length(Likes) - 40-2
                Y(a,2) = 1;
            end
        end
        if length(R1{a,b}) == length(Grape)
            Z(a,3) = 1;
            if sum(R1{a,b}(21:end-20) == Grape(21:end-20)) >= length(Grape) - 40-2
                Y(a,3) = 1;
            end
        end
    end
end

ZL = zeros(length(Z),1);
for c = 1 : length(Z)
    if sum(Z(c,:)) == 3
        ZL(c) = 1;
    end
end
sum(ZL)

X = zeros(length(Y),1);
for c = 1 : length(Y)
    if sum(Y(c,:)) == 3
        X(c) = 1;
    end
end
sum(X)
%% file 3 ECC
R1fun = ~cellfun('isempty',R1);
F1 = cell(length(R1),1);
for a = 1 : length(R1)
    if sum(R1fun(a,:)) == 3
        F1{a,1} = R1{a,1};
        F1{a,2} = R1{a,2};
        F1{a,3} = R1{a,3};
    end
end
F1empty = ~cellfun('isempty',F1);
Z1 = F1(F1empty);
Z1 = reshape(Z1,[numel(Z1)/3 3]);

M = zeros(length(Z1),3);
for a = 1 : length(Z1)
    for b = 1 : 3
        clear J I
        if length(Z1{a,b}) > 60
            I = Z1{a,b}(21:end-20);
            if ~contains(I,'N')
                d = {'00','01','10','11'};
                for r = 1 : size(I,1)
                    [~,x] = ismember(I(r,:),'GACT');
                    chr_out = cell2mat(d(x));
                    J(r,:) = chr_out-'0';
                end
                
                if (b == 1) || (b == 3)
                    if rem(length(J),7) <= 1
                        if rem(length(J),7) ~= 0
                            J = J(1:end-1);
                        end

                        J = reshape(J,[7 length(J)/7])';
                        K = bi2de(J)';

                        n = length(K);
                        k = n-2;
                        m = length(de2bi(max(J)));
                        rsK = gf(K,m);
                        [code,cnumerr] = rsdec(rsK,n,k);

                        code = code.x;
                        if b == 1
                            if length(char(code)) ==  length('FrancisCrick')
                                if sum((char(code) == 'FrancisCrick')) == length('FrancisCrick')
                                    M(a,1) = 1;
                                end
                            end
                        elseif b == 3
                            if length(char(code)) ==  length('Grape')
                                if sum((char(code) == 'Grape')) == length('Grape')
                                    M(a,3) = 1;
                                end
                            end
                        end
                    end
                end
                    
                if b == 2
                    if length(Z1{a,b}(21:end-20)) == length(Likes(21:end-20))
                        if sum(Z1{a,b}(21:end-20) == Likes(21:end-20)) >= length(Likes(21:end-20)) - 1
                            M(a,2) = 1;
                        end
                    end
                end
            end
        end
    end
end
for c = 1 : length(M)
    if sum(M(c,:)) ~= 3
        M(c,:) = [0 0 0];
    end
end
sum(M)
%% file 4
elseif m == 4
TS1 = [S13 S14];

Reverse = ApplePrimers{2};
A_F = strfind(Reverse,'A');
T_F = strfind(Reverse,'T');
G_F = strfind(Reverse,'G');
C_F = strfind(Reverse,'C');
S_comp = Reverse;
S_comp(A_F) = 'T';
S_comp(T_F) = 'A';
S_comp(G_F) = 'C';
S_comp(C_F) = 'G';
rev = flip(S_comp);

S = cell(1,length(TS1));
for a = 1 : length(TS1)
    if sum(TS1{a}(1:length(rev)) == rev) >= length(rev)-2
        Reverse = TS1{a}(1:BPsz4);
        A_F = strfind(Reverse,'A');
        T_F = strfind(Reverse,'T');
        G_F = strfind(Reverse,'G');
        C_F = strfind(Reverse,'C');
        S_comp = Reverse;
        S_comp(A_F) = 'T';
        S_comp(T_F) = 'A';
        S_comp(G_F) = 'C';
        S_comp(C_F) = 'G';
        S{a} = flip(S_comp);
    else
        S{a} = TS1{a}(1:BPsz4);
    end
end
T = cell(length(S),1); % 빈 셀 생성
for a = 1 : length(S)
    if sum(S{a}(1:20) == J_V_NPrimers{1}) >= 18 % 단어 F primer 비교, 18개 이상 일치하면 저장
        T{a} = S{a};
    end
end
Tempty = ~cellfun('isempty',T);
TT = T(Tempty); % 프라이머 분류 시퀀스

%%
R1 = cell(length(TT),3);
for b = 1 : length(TT)
    for c = 40 : length(TT{1})
        if sum(TT{b}(c-19:c) == J_V_NPrimers{2}) >= 18
            R1{b,1} = TT{b}(1:c);
            break
        end
    end
    for d = 60 : length(TT{1})
        if sum(TT{b}(d-19:d) == HasPrimers{1}) >= 18
            for e = 80 : length(TT{1})
                if sum(TT{b}(e-19:e) == HasPrimers{2}) >= 18
                    R1{b,2} = TT{b}(d-19:e);
                break
                end
            end
        end
    end
    for f = 100 : length(TT{1})
        if sum(TT{b}(f-19:f) == ApplePrimers{1}) >= 18
            for g = 80 : length(TT{1})
                if sum(TT{b}(g-19:g) == ApplePrimers{2}) >= 18
                    R1{b,3} = TT{b}(f-19:g);
                break
                end
            end
        end
    end
end
R1fun = ~cellfun('isempty',R1);
QW = cell(length(R1fun),1);
for a = 1 : size(R1fun,1)
    if sum(R1fun(a,:)) == 3
        QW{a,:} = R1fun(a,:);
    end
end       
QWempty = ~cellfun('isempty',QW);
QQW4 = QW(QWempty);  
length(QQW4)
%% file 4 Perfect Matching (단어만)
Y = zeros(length(R1),3);
Z = zeros(length(R1),3);
for a = 1 : length(R1)
    for b = 1 : 3
        if length(R1{a,b}) == length(J_V_N)
            Z(a,1) = 1;
            if sum(R1{a,b}(21:end-20) == J_V_N(21:end-20)) >= length(J_V_N) - 40 -2
                Y(a,1) = 1;
            end
        end
        if length(R1{a,b}) == length(Has)
            Z(a,2) = 1;
            if sum(R1{a,b}(21:end-20) == Has(21:end-20)) >= length(Has) - 40 -2
                Y(a,2) = 1;
            end
        end
        if length(R1{a,b}) == length(Apple)
            Z(a,3) = 1;
            if sum(R1{a,b}(21:end-20) == Apple(21:end-20)) >= length(Apple) - 40 -2
                Y(a,3) = 1;
            end
        end
    end
end

ZL = zeros(length(Z),1);
for c = 1 : length(Z)
    if sum(Z(c,:)) == 3
        ZL(c) = 1;
    end
end
sum(ZL)

X = zeros(length(Y),1);
for c = 1 : length(Y)
    if sum(Y(c,:)) == 3
        X(c) = 1;
    end
end
sum(X)
%% file 4 ECC
R1fun = ~cellfun('isempty',R1);
F1 = cell(length(R1),1);
for a = 1 : length(R1)
    if sum(R1fun(a,:)) == 3
        F1{a,1} = R1{a,1};
        F1{a,2} = R1{a,2};
        F1{a,3} = R1{a,3};
    end
end
F1empty = ~cellfun('isempty',F1);
Z1 = F1(F1empty);
Z1 = reshape(Z1,[numel(Z1)/3 3]);

M = zeros(length(Z1),3);
for a = 1 : length(Z1)
    for b = 1 : 3
        clear J I
        if length(Z1{a,b}) > 60
            I = Z1{a,b}(21:end-20);
            if ~contains(I,'N')
                d = {'00','01','10','11'};
                for r = 1 : size(I,1)
                    [~,x] = ismember(I(r,:),'GACT');
                    chr_out = cell2mat(d(x));
                    J(r,:) = chr_out-'0';
                end

                if b == 2
                    if length(Z1{a,b}(21:end-20)) == length(Has(21:end-20))
                        if sum(Z1{a,b}(21:end-20) == Has(21:end-20)) >= length(Has(21:end-20)) - 1
                            M(a,b) = 1;
                        end
                    end
                end
                
                if (b == 1) || (b == 3)
                    if rem(length(J),7) <= 1
                        if rem(length(J),7) ~= 0
                            J = J(1:end-1);
                        end

                        J = reshape(J,[7 length(J)/7])';
                        K = bi2de(J)';

                        n = length(K);
                        k = n-2;
                        m = length(de2bi(max(J)));
                        rsK = gf(K,m);
                        [code,cnumerr] = rsdec(rsK,n,k);

                        code = code.x;
                        if b == 1
                            if length(char(code)) ==  length('JohnVonNeumann')
                                if sum((char(code) == 'JohnVonNeumann')) == length('JohnVonNeumann')
                                    M(a,b) = 1;
                                end
                            end
                        elseif b == 3
                            if length(char(code)) ==  length('Apple')
                                if sum((char(code) == 'Apple')) == length('Apple')
                                    M(a,b) = 1;
                                end
                            end
                        end
                    end
                end
            end
        end
    end
end
for c = 1 : length(M)
    if sum(M(c,:)) ~= 3
        M(c,:) = [0 0 0];
    end
end
sum(M)
%% file 5
TS1 = [S15 S16];
TQ1 = [Q15 Q16];
T = cell(length(TS1),1); % 빈 셀 생성
U = cell(length(TS1),1);
for a = 1 : length(TS1)
    if sum(TS1{a}(1:20) == DNAdataPrimers{1}) >= 18 % 단어 F primer 비교, 18개 이상 일치하면 저장
        T{a} = TS1{a};
        U{a} = TQ1{a};
    end
end
Tempty = ~cellfun('isempty',T);
TT = T(Tempty); % 프라이머 분류 시퀀스

Uempty = ~cellfun('isempty',U);
UU = U(Uempty); % 프라이머 분류 시퀀스

R1 = cell(length(TT),4);
for b = 1 : length(TT)
    for c = 40 : length(TT{1})
        if sum(TT{b}(c-19:c) == DNAdataPrimers{2}) >= 18
            R1{b,1} = TT{b}(1:c);
            break
        end
    end
    for d = 60 : length(TT{1})
        if sum(TT{b}(d-19:d) == StoresPrimers{1}) >= 18
            for e = 80 : length(TT{1})
                if sum(TT{b}(e-19:e) == StoresPrimers{2}) >= 18
                    R1{b,2} = TT{b}(d-19:e);
                break
                end
            end
        end
    end
    for f = 100 : length(TT{1})
        if sum(TT{b}(f-19:f) == ApplePrimers{1}) >= 18
            for g = 120 : length(TT{1})
                if sum(TT{b}(g-19:g) == ApplePrimers{2}) >= 18
                    R1{b,3} = TT{b}(f-19:g);
                break
                end
            end
        end
    end
    for h = 140 : length(TT{1})
        if sum(TT{b}(h-19:h) == OrangePrimers{1}) >= 18
            for i = 160 : length(TT{1})
                if sum(TT{b}(i-19:i) == OrangePrimers{2}) >= 18
                    R1{b,4} = TT{b}(h-19:i);
                break
                end
            end
        end
    end
end

R1fun = ~cellfun('isempty',R1);
QW = cell(length(R1fun),1);
for a = 1 : size(R1fun,1)
    if sum(R1fun(a,:)) == 4
        QW{a,:} = R1fun(a,:);
    end
end       
QWempty = ~cellfun('isempty',QW);
QQW5 = QW(QWempty);  
length(QQW5)

%% file 5 Perfect Matching (단어만)
Y = zeros(length(R1),4);
for a = 1 : length(R1)
    for b = 1 : 4
        if length(R1{a,b}) == length(DNAdata)
            if sum(R1{a,b}(21:end-20) == DNAdata(21:end-20)) >= length(DNAdata) - 40 - 2
                Y(a,1) = 1;
            end
        end
        if length(R1{a,b}) == length(Stores)
            if sum(R1{a,b}(21:end-20) == Stores(21:end-20)) >= length(Stores) - 40 - 2
                Y(a,2) = 1;
            end
        end
        if length(R1{a,b}) == length(Apple)
            if sum(R1{a,b}(21:end-20) == Apple(21:end-20)) >= length(Apple) - 40 - 2
                Y(a,3) = 1;
            end
        end
        if length(R1{a,b}) == length(Orange)
            if sum(R1{a,b}(21:end-20) == Orange(21:end-20)) >= length(Orange) - 40 - 2
                Y(a,4) = 1;
            end
        end
    end
end

X = zeros(length(Y),1);
for c = 1 : length(Y)
    if sum(Y(c,:)) == 4
        X(c) = 1;
    end
end
sum(X)
%% file 6
TS1 = [S17 S18];
TQ1 = [Q17 Q18];
T = cell(length(TS1),1); % 빈 셀 생성
U = cell(length(TS1),1);
for a = 1 : length(TS1)
    if sum(TS1{a}(1:20) == DNAdataPrimers{1}) >= 18 % 단어 F primer 비교, 18개 이상 일치하면 저장
        T{a} = TS1{a};
        U{a} = TQ1{a};
    end
end
Tempty = ~cellfun('isempty',T);
TT = T(Tempty); % 프라이머 분류 시퀀스

Uempty = ~cellfun('isempty',U);
UU = U(Uempty); % 프라이머 분류 시퀀스

R1 = cell(length(TT),6);
for b = 1 : length(TT)
    for c = 40 : length(TT{1})
        if sum(TT{b}(c-19:c) == DNAdataPrimers{2}) >= 18
            R1{b,1} = TT{b}(1:c);
            break
        end
    end
    for d = 60 : length(TT{1})
        if sum(TT{b}(d-19:d) == StoresPrimers{1}) >= 18
            for e = 80 : length(TT{1})
                if sum(TT{b}(e-19:e) == StoresPrimers{2}) >= 18
                    R1{b,2} = TT{b}(d-19:e);
                break
                end
            end
        end
    end
    for f = 80: length(TT{1})
        if sum(TT{b}(f-19:f) == ParallellyPrimers{1}) >= 18
            for g = 100 : length(TT{1})
                if sum(TT{b}(g-19:g) == ParallellyPrimers{2}) >= 18
                    R1{b,3} = TT{b}(f-19:g);
                break
                end
            end
        end
    end
    for h = 140 : length(TT{1})
        if sum(TT{b}(h-19:h) == ApplePrimers{1}) >= 18
            for i = 160 : length(TT{1})
                if sum(TT{b}(i-19:i) == ApplePrimers{2}) >= 18
                    R1{b,4} = TT{b}(h-19:i);
                break
                end
            end
        end
    end
    for j = 140 : length(TT{1})
        if sum(TT{b}(j-19:j) == OrangePrimers{1}) >= 18
            for k = 160 : length(TT{1})
                if sum(TT{b}(k-19:k) == OrangePrimers{2}) >= 18
                    R1{b,5} = TT{b}(j-19:k);
                break
                end
            end
        end
    end
    for l = 140 : length(TT{1})
        if sum(TT{b}(l-19:l) == GrapePrimers{1}) >= 18
            for m = 160 : length(TT{1})
                if sum(TT{b}(m-19:m) == GrapePrimers{2}) >= 18
                    R1{b,6} = TT{b}(l-19:m);
                break
                end
            end
        end
    end
end
%% file 6 Perfect Matching (단어만)
Y = zeros(length(R1),6);
for a = 1 : length(R1)
    for b = 1 : 6
        if length(R1{a,b}) == length(DNAdata)
            if sum(R1{a,b}(21:end-20) == DNAdata(21:end-20)) >= length(DNAdata) - 40 - 2 % 끝에 단어마다 주석처리할 필요 있음
                Y(a,1) = 1;
            end
        end
        if length(R1{a,b}) == length(Stores)
            if sum(R1{a,b}(21:end-20) == Stores(21:end-20)) >= length(Stores) - 40 - 2
                Y(a,2) = 1;
            end
        end
        if length(R1{a,b}) == length(Parallelly)
            if sum(R1{a,b}(21:end-20) == Parallelly(21:end-20)) >= length(Parallelly) - 40 - 2
                Y(a,3) = 1;
            end
        end
        if length(R1{a,b}) == length(Apple)
            if sum(R1{a,b}(21:end-20) == Apple(21:end-20)) >= length(Apple) - 40 - 2
                Y(a,4) = 1;
            end
        end
        if length(R1{a,b}) == length(Orange)
            if sum(R1{a,b}(21:end-20) == Orange(21:end-20)) >= length(Orange) - 40 - 2
                Y(a,5) = 1;
            end
        end
        if length(R1{a,b}) == length(Grape)
            if sum(R1{a,b}(21:end-20) == Grape(21:end-20)) >= length(Grape) - 40
                Y(a,6) = 1;
            end
        end
    end
end

X = zeros(length(Y),1);
for c = 1 : length(Y)
    if sum(Y(c,:)) == 4
        X(c) = 1;
    end
end
sum(X)
end
%% Codon Bar
G = cell(length(TT),1);
H = cell(length(UU),1);
for a = 1 : length(G)
    Temp = TT{a};
    if sum(Temp(length(file1)-19:length(file1))== ApplePrimers{2}) >= 18
        G{a} = TT{a};
        H{a} = UU{a};
    end
end
Gempty = ~cellfun('isempty',G);
G = G(Gempty);
Hempty = ~cellfun('isempty',H);
H = H(Hempty);

W = zeros(length(G),301); % 임의로 생성
for a = 1 : length(G)
    M = G{a};
    W(a,:) = M;
end
W = char(W); % 분류된것

H = cell2mat(H);

N = cell(length(file1),1);
for b = 1 : length(file1)
    U(b,1) = length(strfind(W(:,b)','A')); % A가 포함되어 있는 개수
    U(b,2) = length(strfind(W(:,b)','T')); % T가 포함되어 있는 개수
    U(b,3) = length(strfind(W(:,b)','C')); % C가 포함되어 있는 개수
    U(b,4) = length(strfind(W(:,b)','G')); % G가 포함되어 있는 개수
    N{b,1} = [double(H(strfind(W(:,b)','A')))-33 double(H(strfind(W(:,b)','T')))-33 ...
        double(H(strfind(W(:,b)','C')))-33 double(H(strfind(W(:,b)','G')))-33];
end

for c = 1 : length(U)
    K(c,1) = U(c,1)/sum(U(c,:))*100; % codon 비율 백분율로 표현
    K(c,2) = U(c,2)/sum(U(c,:))*100;
    K(c,3) = U(c,3)/sum(U(c,:))*100;
    K(c,4) = U(c,4)/sum(U(c,:))*100;
end

bar(K,'stacked')
title('YMS1')
legend('A','T','C','G')
xlim([0 length(file1)+1])

%% Qscore Plot
for a = 1 : length(N)
    while length(N{a}) < length(H)
        N{a} = [N{a} mean(N{a})];
    end
end

F = cell(length(N),1);
for a = 1 : length(N)
    M = sort(N{a});
    N{a} = M(round(length(H)*0.1)+1:end-round(length(H)*0.1));
    [C,~,~] = unique(N{a});
    Empty = zeros(length(C),2);
    for b = 1 : length(C)
        Empty(b,1) = sum(N{a} == C(b));
        Empty(b,2) = C(b);
    end
    F{a} = round(Empty);
end
% 
% plot(F)
% ylim([0 37])
% xlim([0 length(file1)])
% x = 1 : 10 : length(file1)+1;
% xticks(x)
%% 이 뒤 스크립트는 무시하세요
% SR = R1(:,1:4);
% SR = [R1(:,1:3) R1(:,5)];
SR = [R1(:,1:3) R1(:,6)];
R1fun = ~cellfun('isempty',SR);
QW = cell(length(R1fun),1);
for a = 1 : size(R1fun,1)
    if sum(R1fun(a,:)) == 4
        QW{a,:} = R1fun(a,:);
    end
end       
QWempty = ~cellfun('isempty',QW);
QQW6 = QW(QWempty);  
length(QQW6)
%%
R = cell(length(TT),2);
for b = 1 : length(TT)
    for c = 60 : length(TT{1})
        if sum(TT{b}(c-19:c) == file1(end-19:end)) >= 18
            R{b,1} = TT{b}(1:c);
            R{b,2} = c;
            break
        end
    end
end

R1 = R(:,1);
Rempty1 = ~cellfun('isempty',R1);
RR1 = R1(Rempty1);

R2 = R(:,2);
Rempty2 = ~cellfun('isempty',R2);
RR2 = cell2mat(R2);

J = cell(length(RR1),1);
for a = 1 : length(RR1)
    M = RR1{a};
    if length(M) == length(file1)
        J{a} = M;
    end
end
Jempty = ~cellfun('isempty',J);
J = J(Jempty);
% 이걸로 FASTQ 잘라내기 -> 잘라낸 파일에서 다른 primer도 찾기 -> ligation이 된거니까

D = cell(length(J),1);
for a = 1 : length(J)
    M = J{a};
    if length(M) == length(file1)
        if sum(M(1:length(file1))==file1) >= length(file1)
            D{a} = M;
        end
    end
end
Dempty = ~cellfun('isempty',D);
D = D(Dempty);

% length(RR1)
SameLength = length(J)
PerfectMatching = length(D)
% csvwrite('file6_3.csv',RR2)


%%
R = cell2mat(TQ1');
T = cell(length(TS1),1);
for a = 1 : length(R)
    for b = 1 : length(R(a,:))
        if double(R(a,b))-33 < 35
            T{a} = R(a,1:b);
        end
    end
end
% erase(a,' ') a변수에서 ' ' 두번째 input 값을 삭제
%% 301bp 이하
% clearvars -except T* file* % 지정한 변수 이외의 값을 제거
TQ1 = [Q1 Q2];
TS1 = [S1 S2];
for a = 1 : length(TQ1)
    W = TQ1{a};
    QScore = double(W)-33;
    if mean(QScore) < 35
        TS1{a} = [];
    end
end
TS1empty = ~cellfun('isempty',TS1);
TS1 = TS1(TS1empty);
file1 = file1;

Z = cell(length(TS1),1);
Len = zeros(length(TS1),1);
for a = 1 : length(TS1)
    M = TS1{a};
    if sum(M(1:length(file1))==file1) >= length(file1)
        Z{a} = M;
    end
    Len(a,1) = length(M);
end
Zempty = ~cellfun('isempty',Z);
Z = Z(Zempty);
length(TS1)
% A6_1 = length(Z)

Zmat = cell2mat(TS1');
[M,F,C] = mode(Zmat(:,1:length(file1)));
Mratio = sum(M(1:length(file1)) == file1)/length(file1)

X = categorical(C);
%%
Y = cell2mat(Z);
for a = 1 : length(Z)
    E(a) = sum(Y(a,1:271) == file1);
end
%% 301 이상
% clearvars -except T* file* S* Q*
% for a = 1 : length(S10)
%     W = Q10{a};
%     QScore = double(W)-33;
%     if mean(QScore(201:300)) < 30
%         S10{a} = [];
%     end
% end
% Tempty = ~cellfun('isempty',S10);
% S10 = S10(Tempty);
% length(S10)

Z = cell(length(TS2_1),1);
ZR = cell(length(TS2_1),1);
for a = 1 : length(TS2_1)
    M = TS2_1{a};
    if sum(M==file2_1(1:301)) >= 300
        Z{a} = M;
    end
    if sum(M==file2_1(200:500)) >= 250
        ZR{a} = M;
    end
end
Zempty = ~cellfun('isempty',Z);
Z = Z(Zempty);
length(Z)

ZRempty = ~cellfun('isempty',ZR);
ZR = ZR(ZRempty);
length(ZR)