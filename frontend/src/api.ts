export async function api<T>(path:string,init?:RequestInit):Promise<T>{
 const headers=new Headers(init?.headers);
 const token=sessionStorage.getItem('sih-token');
 if(token) headers.set('Authorization',`Bearer ${token}`);
 if(init?.body && !(init.body instanceof FormData)) headers.set('Content-Type','application/json');
 const response=await fetch(`/api${path}`,{...init,headers});
 if(!response.ok){const body=await response.json().catch(()=>({detail:response.statusText}));throw new Error(typeof body.detail==='string'?body.detail:JSON.stringify(body.detail));}
 return response.json();
}
export async function download(path:string,name:string){
 const token=sessionStorage.getItem('sih-token');
 const response=await fetch(`/api${path}`,{headers:token?{Authorization:`Bearer ${token}`}:{}});
 if(!response.ok) throw new Error('Export failed');
 const url=URL.createObjectURL(await response.blob());const a=document.createElement('a');a.href=url;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(url),10000);
}
