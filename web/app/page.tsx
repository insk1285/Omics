import { redirect } from "next/navigation";
import { currentUser } from "@/lib/auth";
import LoginForm from "./login-form";

export default async function Home() {
  if (await currentUser()) redirect("/new");
  return (
    <>
      <h1>RNA-seq 발현 테이블 분석 의뢰</h1>
      <p className="muted">
        count table과 샘플 정보를 올리면 Normalization, DEG, GO, GSEA를 자동으로 수행하고 그림이 포함된 리포트를 드립니다.
        발급받은 접근 코드로 로그인해 주세요.
      </p>
      <LoginForm />
    </>
  );
}
