#include <bits/stdc++.h>
#include <random>

#define max 100000

using namespace std;

    vector<vector<int>> khoangcach=
    {{max,5,6,9,max},
    {5,max,10,2,7},
    {6,10,max,max,15},
    {9,2,max,max,1},
    {max,7,15,1,max}};

    int n=5,m,bestfitness=max;
    vector<int> fitness; //fitness càng nhỏ thích nghi càng tốt
    vector<vector<int>> parent;
    vector<vector<int>> nghiem,solution;

    random_device rd;
    mt19937 gen(rd());
int randInt(int a){

    return uniform_int_distribution<>(0,a)(gen);
}
void nhap(){
    int check;
    cout<<"su dung du lieu mau (nhap 0) tu nhap (nhap 1): "; cin>>check;
    if(check==1) {
            cout<<"nhap so tram: ";cin>>n;
            cout<<"nhap khoang cach giua cac tram (neu khong co nhap mot so am)"<<endl;
            //vector<int> v(n);
            khoangcach.assign(n, vector<int>(n));
            for(int i=0;i<n;i++){
                cout<<i<<": ";
                for(int j=0;j<n;j++){

                    if(j>i){
                    cin>>khoangcach[i][j];
                    khoangcach[j][i]=khoangcach[i][j];
                    }
                    else cout<<khoangcach[i][j]<<" ";
                    if(khoangcach[i][j]<=0||i==j) khoangcach[i][j]=max;

                }
        }
    }
    m=n*100;
    fitness.resize(m);
}
void khoitao(){

    for(int i=0;i<m;i++){
            vector<int> temp;
            for(int j=0;j<n;j++){

                temp.push_back(randInt(n-1));
            }
        nghiem.push_back(temp);
    }
}
void danhgia(){

    for(int i=0;i<m;i++){
       fitness.at(i)=0;
       for(int j=0;j<n-1;j++){
            fitness.at(i) += khoangcach[nghiem.at(i).at(j)][nghiem.at(i).at(j+1)];
            for(int t=j+1;t<n;t++)
                if(nghiem.at(i).at(j)==nghiem.at(i).at(t)) fitness.at(i)+=max; //loại bỏ các cá thể có số trạm lặp lại
       }
       //cout<<fitness.at(i)<<endl;
    }
}

void chonloc(){
    parent.clear();
    vector<int> temp=fitness;
    sort(temp.begin(),temp.end());
    int temporary=temp.at(int(m*80/100));
    for(int i=0;i<m;i++)
        if(fitness.at(i)<=temporary)
            parent.push_back(nghiem.at(i));

}

void laighep(){
    int pSize=parent.size();
    for(int i=0;i<m/20;i++){
        vector<int> con;
        vector<bool> used(n,false);
        int cha=randInt(pSize-1);
        int me=randInt(pSize-1);
        int cur=randInt(n-1);
        con.push_back(cur);
        used.at(cur)=true;
        for(int j=1;j<n;j++){
        int a=find(parent.at(cha).begin(),parent.at(cha).end(),cur)-parent.at(cha).begin();
        int b=find(parent.at(me).begin(),parent.at(me).end(),cur)-parent.at(me).begin();


        int nextCha=parent.at(cha).at((a+1)%n);
        int nextMe=parent.at(me).at((b+1)%n);
        int chosen=-1;

        if(!used.at(nextCha)&&!used.at(nextMe))
        chosen=(khoangcach[cur][nextCha]<khoangcach[cur][nextMe])? nextCha:nextMe;
        else if(!used.at(nextCha)) chosen=nextCha;
        else if(!used.at(nextMe)) chosen=nextMe;
        else
        for(int k=0;k<n;k++)
            if(!used.at(k)){
                chosen=k;
                break;
                }


        con.push_back(chosen);
        used.at(chosen)=true;
        cur=chosen;

        }
        nghiem.at(randInt(m-1))=con;
    }
}


void dotbien(){
        for(int i=0;i<m/20;i++){
            int a=randInt(n-1);
            int b=randInt(n-1);
            int cathe=randInt(m-1);
            swap(nghiem.at(cathe).at(a),nghiem.at(cathe).at(b));
        }
}
void findSolution(){
    vector<int> temp=fitness;
    sort(temp.begin(),temp.end());
    if(bestfitness>temp.front()) {
            bestfitness=temp.front();
            solution.clear();
    }
    for(int i=0;i<m;i++){
        if(fitness.at(i)==bestfitness){
            if(find(solution.begin(),solution.end(),nghiem.at(i))==solution.end())
                solution.push_back(nghiem.at(i));
            break;
        }
    }
}
int main()
{
    nhap();
    khoitao();
    for(int i=0;i<200;i++){
        danhgia();
        findSolution();
        chonloc();
        laighep();
        dotbien();
    }
    cout<<"============"<<endl<<"tim duoc "<<solution.size()<<" phuong an"<<endl;
    for(int i=0;i<solution.size();i++)
    {
        for(int j=0;j<n;j++){
            cout<<solution[i][j]<<", ";
        }
        cout<<endl;
    }
    return 0;
}
